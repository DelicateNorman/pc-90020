# Two membrane witnesses and a sharp chiral bound on triangles

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST).
Equal contributions (50% each): supervision and computational resources.
OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, computation,
derivation, verification and writing.

[Paper](proof.pdf) · [Markdown](proof.md) · [Disk](disk.json) ·
[Catenoid](cat.json) · [Output](check_output.txt) · [Log](log.md) ·
[Redacted research calls and outputs](trace/actions.jsonl)

Partial solution to [PC-90020](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90020),
[proposal #66](https://github.com/OpenRSI-Foundation/physics-commons/issues/66).
The **fixed pair** ties between 0.94351838 and 0.94351839. On
[1, 4.5] the catenoid beats every planar disk-sector unit-bond mesh
with interior directors normal, allowing arbitrary boundary directors.
Section 3 also gives a sharp local triangle inequality for unrestricted
meshes. Neither sector crossing is determined here.

![Mesh geometry, face tilt and the two fixed energy lines](meshes.png)

## Offline verification

Use Python 3.12, python-flint 0.9.0, SymPy 1.14.0 and mpmath 1.3.0.
Leave assertions enabled. The two JSON files store exact coordinates
and unit directors as specified in Section 1. The first two commands
check the geometric and energy data and polynomial bounds for the paper;
the last two are independent diagnostics. The checker is specific to
these mesh constructions. No official checker was listed.

```sh
python3 -B check.py
python3 -B bounds.py
python3 -B coeff.py
python3 -B audit.py
```

To reproduce the optional graphic and paper use NumPy 2.5.5,
Matplotlib 3.11.2, Pandoc and TeX Live:

```sh
python3 -B plot.py
pandoc proof.md -o proof.pdf -H style.tex -V geometry:margin=23mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
```

The search used SciPy 1.18.1 and NumPy. No optimization is needed
to check the results. The research record includes trial programs,
failed checks and fixes, and verification output. Mixed commands
and long third-party documents are excerpted; private information,
administration and unrelated work are omitted.
