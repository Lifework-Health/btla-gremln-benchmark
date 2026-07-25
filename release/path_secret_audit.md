# Path / secret audit

Generated during `release/manuscript-v1` preparation.

## Path / TODO / absolute filesystem matches

**0 matches** outside `third_party/` after removing `/mnt/...` defaults from release-facing
scripts and replacing them with environment variables (`BTLA_BENCH_DATA_ROOT`,
`BTLA_BENCH_RUNS`, `BTLA_MULTIIMICS_GM`, `BTLA_MULTIIMICS_VT`).

Scanned patterns: `TODO|FIXME|XXX|/mnt/|/Users/|Projects/POIAZ|C:\\`

## Secret-like pattern matches

Pattern: `token|password|secret|api[_-]?key|authorization: bearer`

All hits reviewed. **No credentials, tokens, passwords or bearer headers are committed.**

| Class | Disposition |
|---|---|
| `tokenizer` / `GraphTokenizer` | False positive — model API terminology |
| `secreted` protein annotations in Lambert TF resource | False positive — biology text |
| `asttokens` package pin | False positive — dependency name |
| `CURSOR_API_KEY = os.environ.get(...)` | Safe — reads env at runtime; key not stored; scripts skip when unset |

## Conclusion

Path/secret audit **PASS** for public release.
