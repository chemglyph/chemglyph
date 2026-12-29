# dsh-chemglyph

[ChemGlyph](https://github.com/chemglyph/chemglyph) for [DeepSeek Harness](https://github.com/deepseek-ai/deepseek-harness): chemical structures, equations, reaction schemes, and mechanisms with curved arrows, drawn at journal sizes and checked.

ChemGlyph 的 DeepSeek Harness 插件：画结构式、化学方程式、反应式和带弯箭头的反应机理图。按期刊尺寸出图，并核对画的对不对。

## Install · 安装

```bash
dsh plugin --profile web add "github:chemglyph/chemglyph#path:/integrations/dsh"
```

Restart dsh, then ask, for example · 重启 dsh，然后直接说：

- 画薄荷醇的结构式，ACS 期刊格式
- 配平并排版 Fe + O2 -> Fe2O3
- 画溴甲烷和氢氧根的 SN2 机理，带弯箭头
- Draw the acetylation of salicylic acid, with conditions and yield

There is no account and no key. Checked with dsh 0.2.1-rc.3 and 0.4.0-rc.1.

## What it adds · 包含什么

- Six tools from the ChemGlyph server: `render_molecule`, `render_equation`, `render_reaction`, `render_mechanism`, `parse_name` (110,000 English and Chinese names), and `validate_structure`. Figures come with links for PNG, SVG, PDF, and CDXML for ChemDraw.
- A `/chemglyph` skill that tells the model how to use them.

## Where your structures go · 数据去向

The plugin sends each request to `https://chemglyph.fly.dev`, which draws the figure and stores nothing ([privacy](https://chemglyph.fly.dev/privacy)). Do not send confidential structures there. · 每次请求会发到 ChemGlyph 服务器，画完不保存。保密结构请不要发送，改用下面的本机方式。

To keep everything on your own computer, install [uv](https://docs.astral.sh/uv/) and add this to `cordis.patch.yml` in your dsh profile (`~/.dsh/profiles/web/`). It replaces the server with a local one:

```yaml
- id: chemglyph
  config:
    serverName: chemglyph
    transport: stdio
    command: uvx
    args: ['--from', 'chemglyph', 'chemglyph-mcp']
```

If the file has only `[]`, replace it. Check the change before you send anything confidential: `dsh --profile web --dump-config` must show `transport: stdio` under `id: chemglyph`, and no `url`.

Mechanisms need a ChemGlyph release after 0.3.0 in this mode.

MIT license.
