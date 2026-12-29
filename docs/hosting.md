# The hosted server

`python -m chemglyph.hosted` serves ChemGlyph as a remote MCP server at
`/mcp`, for AI apps that run in the browser and cannot start a local program.
Programs can look up and check names at `/api/name` and `/api/check`
([http_api.md](http_api.md)).
It has no accounts. `/` explains how to connect and `/privacy` what happens
to the data.

## How it differs from the local server

- Figures come back in the chat with download links (PNG, SVG, PDF, CDXML).
  A link contains the whole request, compressed; opening it draws the figure
  again. So the server stores nothing.
- There is no access log, because the links in it would show what people
  drew, and the drawing processes have no output, because RDKit prints
  structures it cannot read. `tests/test_hosted.py` checks both.
- Drawings run in separate processes. One that takes longer than 20 seconds
  or more than 2 GB is stopped, and the server goes on.
- Structures are limited to about 300 atoms and schemes to 12 steps.

## Settings

| Variable | Default | |
|---|---|---|
| `PORT` | 8080 | |
| `CHEMGLYPH_PUBLIC_URL` | `http://localhost:PORT` | the address used in links |
| `CHEMGLYPH_WORKERS` | 2 | drawings at the same time, about 200 MB each |
| `CHEMGLYPH_TIMEOUT` | 20 | seconds per drawing |
| `CHEMGLYPH_RATE` | 600 | requests a minute from one address; users of claude.ai share a few addresses, so this cannot be a limit per person |
| `CHEMGLYPH_METRICS_PORT` | off | serve the number of requests of each kind on this port, for monitoring; not for the public |
| `CHEMGLYPH_ONLINE` | off | also look names up in PubChem; the public server leaves it off, so it calls no other service |

## Deployment on Fly.io

The public server is https://chemglyph.fly.dev (connector address
`https://chemglyph.fly.dev/mcp`). `fly.toml` describes one small machine
(1 GB, region iad) that sleeps when idle, which bounds the monthly cost.

With flyctl logged in, from the repository root:

```bash
fly deploy --ha=false
```

Where Fly's remote builder cannot be reached, build and push the image
instead:

```bash
docker build -t registry.fly.io/chemglyph:VERSION .
fly auth docker
docker push registry.fly.io/chemglyph:VERSION
fly deploy --image registry.fly.io/chemglyph:VERSION --ha=false
```

The Deploy workflow in the Actions tab does the same without a terminal. It
needs an organization token from the Fly.io dashboard, stored as the
repository secret `FLY_API_TOKEN`.

## Listing in Claude's connector directory

The directory takes remote servers through claude.ai/directory/manage. It
asks for a title and a read-only or destructive annotation on each tool, a
privacy policy, and documentation; the server has all of these.
