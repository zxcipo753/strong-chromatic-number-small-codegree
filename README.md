# The strong chromatic number of graphs with small codegree

Qian Peng (corresponding author, qianpeng@student.unimelb.edu.au) and Peiwei Wu

10 December 2026 · Version 1.0.0

For fixed $t\ge 2$ and $\varepsilon>0$, a graph of maximum degree at most $d$ has strong chromatic number at most $\lceil(1+\varepsilon)d\rceil$ when $d$ is sufficiently large and every $t$ vertices have at most $\kappa(t,\varepsilon)d$ common neighbors. The strong coloring packs a full set of disjoint independent transversals for every equal-block partition at or above this threshold. The leading coefficient is sharp for every fixed forbidden biclique with both sides of size at least two. The paper also treats unequal blocks for one transversal and lists of low block multiplicity.

[Read the manuscript](strong_chromatic_small_codegree.pdf) · [TeX source](strong_chromatic_small_codegree.tex) · [Finite verification results](verification_summary.json)

## Reproduce the manuscript and finite checks

Run from the directory containing the TeX source. The PDF was built with Tectonic 0.17.0 and its standard LaTeX bundle. Tectonic may need network access on the first build to populate its font and package cache. The Python program uses only the standard library and requires Python 3.8 or later.

```sh
SOURCE_DATE_EPOCH=1796860800 tectonic strong_chromatic_small_codegree.tex
PYTHONHASHSEED=17 python3 -B -W error verify_strong_chromatic_small_codegree.py --output verification_summary.json
PYTHONHASHSEED=913 python3 -B -W error verify_strong_chromatic_small_codegree.py --output - | cmp - verification_summary.json
shasum -a 256 -c SHA256SUMS.txt
```

The proofs of existence, concentration and simultaneous success for graphs of arbitrary order are in the manuscript. The verifier checks the following finite calculations.

| Calculation | Coverage |
| --- | --- |
| Common neighborhoods | Point/tuple double counts, discrete convexity, falling products, and the source threshold on finite incidence systems |
| Balanced localization | Eighteen rational parameter choices, including two local-degree ratios per pair of inputs, tested at 36 rounded degree scales |
| Matching covers | All 256 activations of a small cover, its exact binomial survival distributions, and its residual-degree bounds |
| Nibble arithmetic | Every rounded update in two complete trajectories, respectively 23,081 and 57,703 rounds, through the final local lemma inequality |
| Repair | 3,024 boundary cases, 1,680 seeded cases, and two infeasible slot configurations |
| Graph examples | Stars and star forests, complete bipartite graphs, 48 partitions of the Fano incidence graph, aligned cliques, and the two list examples |

For large degree bounds the survival probability is a rational number with an impractically large denominator. The program encloses it between rational bounds and certifies each integer update by agreement of both endpoints. A finite alternating binomial sum refines an interval if it meets a rounding boundary. Direct rational powers check the method at smaller degrees. Each trajectory has a digest over its ordered degree and list-size updates. The localization inputs test the algebra conditional on the chosen local-degree ratio. The existence threshold for that ratio is provided by Lemma 1b.

In the sharpness examples a single star forces $d+1$ strong colors. To prevent even one transversal at size $d$, put the centers of $d$ disjoint stars together and give each star a private block of leaves. The finite list-coloring instance tests the choice-graph construction with 16 colors per list and maximum block multiplicity two.

## Contents and licenses

The eight payload files consist of the PDF, TeX source, Python verifier, JSON results, this README, citation metadata in `CITATION.cff`, deposit metadata in `.zenodo.json`, and `LICENSE`. The repository checksum manifest covers those eight files. The release manifest covers its archive and four loose payloads.

The manuscript, documentation, metadata and verification data are licensed under CC BY 4.0. The verification software is licensed under MIT. The terms of both licenses are in [LICENSE](LICENSE).

## Rebuild the release archive

This recipe writes the archive to the sibling staging directory. Its members are the files named in the repository manifest, in manifest order. The tar metadata and gzip timestamp are fixed.

```sh
python3 - <<'PY'
import gzip
import tarfile
from pathlib import Path

prefix = "strong-chromatic-number-small-codegree-v1.0.0"
staging = Path("../strong-chromatic-number-small-codegree-release")
staging.mkdir(exist_ok=True)
with (staging / (prefix + ".tar.gz")).open("wb") as output:
    with gzip.GzipFile(filename="", fileobj=output, mode="wb",
                       compresslevel=9, mtime=1796860800) as compressed:
        with tarfile.open(fileobj=compressed, mode="w", format=tarfile.USTAR_FORMAT) as archive:
            for line in Path("SHA256SUMS.txt").read_text().splitlines():
                _, name = line.split("  ", 1)
                path = Path(name)
                info = tarfile.TarInfo(prefix + "/" + name)
                info.size = path.stat().st_size
                info.mtime = 1796860800
                info.mode = 0o755 if name.endswith(".py") else 0o644
                with path.open("rb") as source:
                    archive.addfile(info, source)
PY
```
