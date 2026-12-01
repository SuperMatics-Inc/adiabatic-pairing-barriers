# Readable revision record

## Manuscript changes

Added a plain-language Overview and a results-at-a-glance table. Both state that the full-Gibbs linear-in-frequency pairing ceiling remains open, distinguish the specified failed proof routes from a universal no-go result, and retain the hypotheses and status words used by the paper. Kept the headline statements in the main text with short proof sketches; moved the detailed proofs and derivations to Appendix A, “Full proofs,” under: Zero-free interval; Conditional clustering; Determinant-zero witness; Mollified witness and singularity; Representation invariance and dynamic convexity; Sup-norm cutoff; Static diagonal twist; Static-twist resistance bound; Static marginal curvature; and One-site static-field law. The statements and their mathematical content were not rewritten.

The README now begins with a four-sentence plain-language summary, the route-schematic PNG (1058 px wide), and a compact results table; the existing research-record, scope, replay, citation, and licence material remains below.

## Figures and evidence

- `paper/figures/route-schematic.pdf` and `.png`: schematic of the proof routes and their stated limits, sourced from `paper/main.tex`, Sections 3–7. It is explicitly non-quantitative and says the diagram is not a universal no-go result.
- `paper/figures/cutoff-bound.pdf` and `.png`: the exact displayed cutoff-probability lower-bound equation in Corollary 5.2, evaluated at `κ = 4` and `a = βΩ = 1` over `z = τ^3/(UΩ^2)`. The caption says this plots a bound, not a measurement; `paper/figures/generate_figures.py` generates both figures.

Build command, run from `paper/`:

```sh
D:/dev/tools/tectonic/tectonic.exe -X compile main.tex --keep-logs --outdir ../_readable
```

The build succeeded (exit 0). The final log has no undefined references/citations or overfull boxes; it reports six underfull boxes in short table cells. The generated PDF is intentionally untracked at `_readable/main.pdf`; SHA-256: `509042b3b1dc1ab5aee418077832d99c17fedf785b8bad355ba4ec35fca743e7`. Page count: 11 before (release PDF noted in the existing README and admitted-hash record) and 14 after.

`pdftoppm` was not available in the environment. As a substitute, rendered the only figure/table pages (2 and 3) at 80 dpi with PyMuPDF and inspected both PNGs using the read tool. The table fits without overfull lines; the figures and captions are legible, and the quantitative plot is labeled with its exact source and parameters.

## Verbatim check

Command, run before committing, comparing all theorem-like environments in the original `HEAD:paper/main.tex` with the revised source after whitespace and label/reference normalization:

```sh
python - <<'PY'
from collections import Counter
from pathlib import Path
import re, subprocess
old = subprocess.check_output(['git', 'show', 'HEAD:paper/main.tex'], text=True)
new = Path('paper/main.tex').read_text(encoding='utf-8')
env = re.compile(r'\\begin\{(theorem|lemma|proposition|corollary|conjecture)\}\s*(?:\[[^\]]*\])?(.*?)\\end\{\1\}', re.S)
def statements(text):
    found = []
    for name, body in env.findall(text):
        body = re.sub(r'\\(?:label|ref|eqref)\s*\{[^}]*\}', '', body)
        body = re.sub(r'\s+', ' ', body).strip()
        found.append((name, body))
    return Counter(found)
a, b = statements(old), statements(new)
removed, added = a-b, b-a
print(f'old theorem-like statements: {sum(a.values())}')
print(f'new theorem-like statements: {sum(b.values())}')
print(f'changed/missing after whitespace and label/ref normalization: {sum(removed.values()) + sum(added.values())}')
if removed or added:
    print('VERBATIM-CHECK: FAIL')
    if removed: print('MISSING:', removed)
    if added: print('ADDED:', added)
    raise SystemExit(1)
print('VERBATIM-CHECK: PASS')
PY
```

Output:

```text
old theorem-like statements: 12
new theorem-like statements: 12
changed/missing after whitespace and label/ref normalization: 0
VERBATIM-CHECK: PASS
```
