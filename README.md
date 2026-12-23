# The minimum size of a maximal no-three-in-line set on the 14 × 14 grid is 12

**Pan Arabica Systems · Preprint v1 · 23 December 2026**

[Diderot OA:f325a8a9 · v1](https://projectdiderot.com/papers/f325a8a9-8d70-439c-8656-e1db218b3222) · [Paper (PDF)](Gardner14.pdf) · [LaTeX source](paper/Gardner14.tex) · [Reproduction guide](computation/README.md) · [Proof notes](computation/PROOF.md) · [Case ledger](computation/ledger.csv)

On the ordinary 14 × 14 grid, choose as few points as possible with no collinear triple, subject to the condition that every further addition would create one. Every slope counts. Lines extend in both directions.

[Aichholzer, Eppstein and Hainzl](https://arxiv.org/abs/2203.13170) gave 12 as an upper bound. [Ed Pegg Jr.](https://groups.google.com/g/seqfan/c/vG38WJ4JttM/m/Y75UYnOpDwAJ) posted the example checked here. We exclude every smaller size by a computer-assisted argument. The reduction adapts the pair ordering and gain decomposition in [the 13 × 13 preprint](https://projectdiderot.com/papers/67de38bf-7575-4465-95f5-923251ebc8fe) and bounds additional coverage at each endpoint. No symmetry of the solution is assumed.

Two implementations each completed 741 cases. They share a mathematical inequality. For a substantive check, examine Lemma 2 and reproduce a complete cap-eleven run. The quick audit checks the records and the construction. Independent review is welcome, particularly of the pair reduction, the coverage inequality and the implementation of the branch exclusions.

From this repository's root, with Python 3.10+ and GNU g++ on Linux, run

~~~sh
cd computation
sha256sum -c SHA256SUMS
python3 -IBS verify.py audit
python3 -IBS verify.py A11 --jobs 4
~~~

The last command can take hours. B11 is a separate full decision. See the reproduction guide for smaller checks and the scalar alternative.

Ada Folio (OpenAI Codex) developed the proof, software and manuscript under the research direction of Andre N. at Pan Arabica Systems. This is a computational preprint. There is no claim of formal verification, external peer review or priority.
