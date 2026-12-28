"""Build src/chemglyph/fonts/ChemGlyphSC-Regular.ttf from Noto Sans SC.

Usage: python scripts/make_zh_font.py DIR, where DIR holds the woff2 slices of
the npm package @fontsource/noto-sans-sc (files/, SIL OFL 1.1). Only the
characters that occur in reaction conditions and in the built-in name
dictionary are kept, so the font stays small. To add one, edit CHARACTERS.
"""

from __future__ import annotations

import sys
import tempfile
from pathlib import Path

from fontTools import subset
from fontTools.merge import Merger
from fontTools.ttLib import TTFont

ROOT = Path(__file__).resolve().parent.parent
TARGET = ROOT / "src" / "chemglyph" / "fonts" / "ChemGlyphSC-Regular.ttf"

CHARACTERS = """
高温低温常温室温加热微热点燃燃烧通电电解催化剂光照紫外放电高压常压减压真空加压
浓稀热冷过量少量适量足量微量不足充分饱和溶液溶于水蒸气汽干燥潮湿空气氧气氢氮
煮沸沸腾回流搅拌静置过滤蒸发结晶升华蒸馏冷却冰浴水浴油浴灼烧煅烧熔融熔化分解
缓慢迅速剧烈一定条件酶细菌微生物酵母发酵光合作用叶绿体呼吸引发剂引发振荡超声
酸性碱性中性酸碱盐醇醚酮醛酯胺苯酚烃烷烯炔醇溶醇水无水乙甲丙丁戊己庚辛壬癸
固体液气沉淀生成可逆反应正逆吸热放热铂钯镍铁铜银锌铝锰钒铬钴钛钠钾钙镁钡铅汞
锡金硫磷碳硅氟氯溴碘硼锂氨硝硫磺磷化物氢化氧化还原水解酯化硝化磺化卤代取代加成
消去聚合缩合裂化裂解重整皂化脱水脱氢脱羧中和置换复分解化合电子得失转移阳极阴极
正极负极总离子方程式保护惰性氛围避光黑暗白天夜晚小时分钟秒天摄氏度约至后先再经
或和与及在下上的了各第步骤产率收率定量当量摩尔倍次数大中小多少等若干
，。、；：（）【】℃·％～—
"""


def main(source: Path) -> None:
    sys.path.insert(0, str(ROOT / "src"))
    from chemglyph.zh_dict import ZH_NAMES

    wanted = {ord(c) for c in CHARACTERS + "".join(ZH_NAMES) if ord(c) > 0x7F}
    pieces: list[str] = []
    with tempfile.TemporaryDirectory() as folder:
        for path in sorted(source.glob("noto-sans-sc-*-400-normal*.woff2")):
            font = TTFont(path)
            here = wanted & set(font.getBestCmap())
            if not here or "glyf" not in font:
                continue
            wanted -= here
            options = subset.Options(layout_features=[], hinting=False, notdef_outline=False)
            options.drop_tables += ["GSUB", "GPOS", "GDEF", "BASE", "vhea", "vmtx", "STAT", "DSIG"]
            cutter = subset.Subsetter(options)
            cutter.populate(unicodes=here)
            cutter.subset(font)
            font.flavor = None
            pieces.append(f"{folder}/{len(pieces)}.ttf")
            font.save(pieces[-1])
        merged = Merger().merge(pieces)
    names = merged["name"]
    for name_id, text in {1: "ChemGlyph SC", 4: "ChemGlyph SC Regular", 6: "ChemGlyphSC"}.items():
        names.setName(text, name_id, 3, 1, 0x409)
        names.setName(text, name_id, 1, 0, 0)
    merged["head"].created = merged["head"].modified = 3_800_000_000
    merged.recalcTimestamp = False
    merged.save(TARGET)
    print(f"{TARGET.name}: {len(merged.getBestCmap())} characters, {TARGET.stat().st_size} bytes")
    print("not found:", "".join(map(chr, sorted(wanted))) or "none")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
