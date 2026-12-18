# PC-90274 · Dense jamming on the square torus

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions (50% each).

[Problem #2661](https://github.com/OpenRSI-Foundation/physics-commons/issues/2661) · [Six-page proof](proof.pdf) · [Source and references](submission/proof.md) · [Results](check_output.txt) · [Work log](log.md) · [Selected technical actions](trace/actions.jsonl)

**Partial solution.** For all sufficiently large even sides we prove the uniform exponential upper-tail comparison for every threshold at or above one third, in fact from 0.3311. For the lower tail we cover densities through 0.297 and also 0.3311 through 0.363. The open lower-tail interval is (0.297, 0.3311).

A weighted two-seam count controls the static law. We force a checkerboard in a fraction of the columns and let the rest jam normally, paying a subextensive cost to separate the regions. For sparse outcomes, a parity split makes it possible to improve the individual probability bound by contracting chains.

### Reproduction

Python 3.12.3 (standard library) with assertions enabled, GCC 13.3.0, C++17. From this directory:

```sh
g++ -O3 -std=c++17 -Wall -Wextra submission/diamond.cpp -o diamond
./diamond
g++ -O3 -std=c++17 -Wall -Wextra submission/forward.cpp -o forward
./forward
python3 -IB submission/check.py
python3 -IB submission/audit.py
```

The two diamond calculations run separately; both are integer lower bounds. The primary transfers use 32 iterations before the test, the independent ones 39. Matrix ratio decimals are for display only. The finite checks do not replace review of the analytic arguments.

For the previously established overlap bound use [these three files at one revision](https://github.com/DelicateNorman/pc-open-questions-20261216/tree/511286ec6ab84c09f83286a4163bf567a4c0bdd5/jammed): density.md, verify.cpp and cuts.txt. In their directory:

```sh
g++ -O2 -Wall -Wextra -std=c++17 verify.cpp -o window
./window cuts.txt
```

Build the paper with Pandoc and TeX Live:

```sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
```

OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, proof, code, checks and writing. Text and data: CC BY 4.0. Code: Apache-2.0. External sources retain their own terms.
