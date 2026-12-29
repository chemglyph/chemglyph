// Provides the "chemglyph" skill; the drawing tools come from the MCP server
// that cordis.patch.yml connects.
import { readFile } from 'node:fs/promises'
import { fileURLToPath } from 'node:url'

const BODY = new URL('./skill/chemglyph.md', import.meta.url)
const BUNDLED_RANK = 600 // BUNDLED_SKILL_RANK of @deepseek-ai/dsh-skill

const skill = {
  name: 'chemglyph',
  description:
    'Draw chemical structures, equations, reaction schemes, and mechanisms with curved arrows ' +
    'for papers, slides, and teaching. 画结构式、化学方程式、反应式和带弯箭头的反应机理图。',
  invocation: { modelInvocable: true, userInvocable: true },
  provider: 'chemglyph',
  source: 'bundled',
  resourceBase: { kind: 'directory', path: fileURLToPath(new URL('./skill/', import.meta.url)) },
}

const provider = {
  name: 'chemglyph',
  list: async () => [{ ...skill, rank: BUNDLED_RANK, locator: BODY }],
  get: async () => ({ ...skill, content: await readFile(BODY, 'utf8') }),
}

export const name = 'chemglyph-skill'
export const inject = ['skills']

export function apply(ctx) {
  ctx.skills.registerProvider(() => provider)
}
