# Local worktree inventory (not silently omitted)

The dirty analysis worktree at `btla-gremln-benchmark` on branch
`multiomics-evidence-audit-v1` was left untouched.

At release prep time:
- `origin/main` had already merged PR #12 (`multiomics-evidence-audit-v1`).
- The analysis worktree still had ~134 uncommitted paths (table renumbering,
  figure redesign scripts, notebook narrative edits, local publication assets).
- Those uncommitted BTLA-derived artifacts were **not** imported into this
  public-code release because written clearance is absent.
- Public-safe narrative/path fixes were re-applied selectively in this clean
  worktree rather than copying restricted outputs.

Pinned GREmLN submodule: `e1c5d8edbe2fe96568ff5451f15bc691722bb6a1`
