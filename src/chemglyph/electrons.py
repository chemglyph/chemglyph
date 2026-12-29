"""Follow the curved arrows of a mechanism step and see what they give.

Electrons are kept where the Lewis structure has them: on atoms (lone pairs
and unpaired electrons) and in bonds. A curved arrow moves two of them, a
fishhook one. After all arrows of a step have moved, bonds, charges, and
radicals follow from the count, so the step can be compared with the next
structures and with the octet rule. Nothing is predicted: only the arrows the
caller gave are applied.
"""

from __future__ import annotations

import itertools
from collections import Counter
from dataclasses import dataclass, field

from rdkit import Chem

from .errors import ChemGlyphReactionError

_ORDERS = {2: Chem.BondType.SINGLE, 4: Chem.BondType.DOUBLE, 6: Chem.BondType.TRIPLE}
_OCTET = {"B", "C", "N", "O", "F"}
# Main-group elements, whose Lewis structures the count describes.
_COUNTED = {1, *range(5, 10), *range(13, 18), *range(31, 36), *range(49, 54), 3, 11, 12, 19}


@dataclass(frozen=True)
class CurvedArrow:
    """From an atom's electrons or a bond to an atom or a (forming) bond.

    Atoms are numbers in the molecule the step starts from; a bond is a pair.
    """

    source: tuple[int, ...]
    target: tuple[int, ...]
    electrons: int = 2


@dataclass
class Outcome:
    """What the arrows of one step give.

    ``products`` has one SMILES per fragment, ``changed`` those with an atom
    that took part in an arrow. ``problems`` are violations of the electron
    count; with any of them the products may be missing.
    """

    products: list[str] = field(default_factory=list)
    changed: list[str] = field(default_factory=list)
    problems: list[str] = field(default_factory=list)


def push(mol: Chem.Mol, arrows: list[CurvedArrow], names: dict[int, str]) -> list[Outcome]:
    """Apply the arrows to ``mol``; one outcome per way to read them.

    An arrow from a bond to an atom outside it makes a new bond from one end
    of the old one, and the drawing does not say which. Each reading gives an
    outcome, the clean ones first. ``names`` are the atoms' names in messages.
    """
    readings = []
    for arrow in arrows:
        open_end = len(arrow.source) == 2 and len(arrow.target) == 1
        open_end = open_end and arrow.target[0] not in arrow.source
        readings.append(arrow.source if open_end else (None,))
    outcomes = [_apply(mol, arrows, ends, names) for ends in itertools.product(*readings)]
    return sorted(outcomes, key=lambda outcome: len(outcome.problems))


def countable(mol: Chem.Mol) -> bool:
    """Whether the count describes this structure: main-group elements, ordinary bonds."""
    return all(atom.GetAtomicNum() in _COUNTED for atom in mol.GetAtoms()) and all(
        bond.GetBondType()
        in (
            Chem.BondType.SINGLE,
            Chem.BondType.DOUBLE,
            Chem.BondType.TRIPLE,
            Chem.BondType.AROMATIC,
        )
        for bond in mol.GetBonds()
    )


def lone_electrons(mol: Chem.Mol) -> list[int]:
    """Electrons on each atom that are in no bond."""
    kekulized = _kekulized(mol)
    table = Chem.GetPeriodicTable()
    found = []
    for atom in kekulized.GetAtoms():
        bonds = sum(int(bond.GetBondTypeAsDouble()) for bond in atom.GetBonds())
        found.append(
            table.GetNOuterElecs(atom.GetAtomicNum())
            - atom.GetFormalCharge()
            - bonds
            - atom.GetTotalNumHs()
        )
    return found


def _kekulized(mol: Chem.Mol) -> Chem.Mol:
    copy = Chem.Mol(mol)
    Chem.Kekulize(copy, clearAromaticFlags=True)
    return copy


def _apply(mol: Chem.Mol, arrows: list[CurvedArrow], ends: tuple, names: dict[int, str]) -> Outcome:
    kekulized = _kekulized(mol)
    alone = lone_electrons(mol)
    shared: Counter[tuple[int, int]] = Counter()
    for bond in kekulized.GetBonds():
        shared[_pair(bond.GetBeginAtomIdx(), bond.GetEndAtomIdx())] = 2 * int(
            bond.GetBondTypeAsDouble()
        )
    hydrogens = [atom.GetTotalNumHs() for atom in kekulized.GetAtoms()]
    outcome = Outcome()

    def name(*atoms: int) -> str:
        return "-".join(names[atom] for atom in atoms)

    # All arrows start from the structure as drawn, so sources are checked first.
    leaving: Counter[tuple[int, ...]] = Counter()
    for arrow in arrows:
        source = arrow.source if len(arrow.source) == 1 else _pair(*arrow.source)
        leaving[source] += arrow.electrons
    for source, count in leaving.items():
        available = alone[source[0]] if len(source) == 1 else shared[source]
        if available < count:
            what = "no lone pair" if count == 2 and available < 2 else f"only {available} electrons"
            if len(source) == 2:
                what = "no bond" if not available else f"only {available} electrons"
            outcome.problems.append(f"an arrow starts at {name(*source)}, which has {what} to give")
    if outcome.problems:
        return outcome

    for arrow, end in zip(arrows, ends, strict=True):
        if len(arrow.source) == 1:
            alone[arrow.source[0]] -= arrow.electrons
        else:
            shared[_pair(*arrow.source)] -= arrow.electrons
        if len(arrow.target) == 2:
            shared[_pair(*arrow.target)] += arrow.electrons
        elif end is not None:
            shared[_pair(end, arrow.target[0])] += arrow.electrons
        elif len(arrow.source) == 1:
            shared[_pair(arrow.source[0], arrow.target[0])] += arrow.electrons
        else:
            alone[arrow.target[0]] += arrow.electrons

    for pair, count in shared.items():
        if count % 2:
            outcome.problems.append(
                f"the bond {name(*pair)} is left with {count} electrons: a one-electron arrow "
                "is missing its partner"
            )
        elif count > 6:
            outcome.problems.append(f"the bond {name(*pair)} would hold {count} electrons")
    for atom in kekulized.GetAtoms():
        index = atom.GetIdx()
        around = sum(count for pair, count in shared.items() if index in pair)
        total = alone[index] + around + 2 * hydrogens[index]
        full = 2 if atom.GetAtomicNum() == 1 else 8 if atom.GetSymbol() in _OCTET else None
        if full is not None and total > full:
            outcome.problems.append(f"{name(index)} would have {total} electrons around it")
    if outcome.problems:
        return outcome

    table = Chem.GetPeriodicTable()
    built = Chem.RWMol()
    touched = {atom for arrow in arrows for atom in (*arrow.source, *arrow.target)}
    for atom in kekulized.GetAtoms():
        index = atom.GetIdx()
        new = Chem.Atom(atom.GetAtomicNum())
        new.SetIsotope(atom.GetIsotope())
        around = sum(count for pair, count in shared.items() if index in pair)
        new.SetFormalCharge(
            table.GetNOuterElecs(atom.GetAtomicNum())
            - alone[index]
            - around // 2
            - hydrogens[index]
        )
        new.SetNumExplicitHs(hydrogens[index])
        new.SetNoImplicit(True)
        new.SetNumRadicalElectrons(alone[index] % 2)
        built.AddAtom(new)
    for (i, j), count in shared.items():
        if count:
            built.AddBond(i, j, _ORDERS[count])
    for atoms in Chem.GetMolFrags(built):
        smiles = plain_smiles(built, atoms)
        outcome.products.append(smiles)
        if touched & set(atoms):
            outcome.changed.append(smiles)
    return outcome


def plain_smiles(mol: Chem.Mol, atoms: tuple[int, ...] | None = None) -> str:
    """Canonical SMILES of a molecule or fragment, without atom maps, stereo, or drawn H."""
    from .molecule import quiet

    copy = Chem.RWMol(mol)
    if atoms is not None:
        for index in sorted(set(range(mol.GetNumAtoms())) - set(atoms), reverse=True):
            copy.RemoveAtom(index)
    for atom in copy.GetAtoms():
        atom.SetAtomMapNum(0)
    result = copy.GetMol()
    Chem.RemoveStereochemistry(result)
    with quiet():
        try:
            Chem.SanitizeMol(result)
            result = Chem.RemoveHs(result)
        except (Chem.MolSanitizeException, ValueError):
            pass  # an unusual valence: compare it as it stands
    return Chem.MolToSmiles(result)


def _pair(i: int, j: int) -> tuple[int, int]:
    if i == j:
        raise ChemGlyphReactionError("a bond in an arrow needs two different atoms")
    return (i, j) if i < j else (j, i)
