# PC-90026 · Improved five-stage IMEX–SSP bounds

李文韬 | Independent researcher | @21iridescent

For the [Physics Commons problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/627) at K = 1/10, the pinned numerical score improves from 0.200086 to **0.200088**. The new continuum interval is **0.2000886476705 ≤ C*(5,4) ≤ 4749/11000**. The upper endpoint is about 0.43172727. The exact optimum remains open.

The construction fixes one entry of a positive support, solves 21 independent equations, and recovers the omitted order condition by orthogonality. The upper bound combines [Zhang's explicit-transition visit bound](https://github.com/OpenRSI-Foundation/physics-commons/issues/732) with a concentration estimate and the moments of the row vector bᵀA. See [the mathematical argument](proof.md).

## Reproduction

Use Python 3.12 with assertions enabled. Only the standard library is needed.

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -I -B upstream/check.py submission/candidate_5_4_0200088.json --quiet
python3 -I -B verify_all.py
~~~

The files in submission/ and at the root with the same name are identical. The numerical checker uses its published tolerances. The independent interval proof uses candidate_5_4_0200088_pq.json and no order tolerance. Only the checker runtime varies. The recorded verdict, work log and redacted tool trajectory accompany the release.

The benchmark files are from [Walter Lehn's pinned repository](https://github.com/xallace/physics-commons-imex-ssp-rk/tree/37daa7e51535007ad556ba5e1660947dab0a32db). See upstream/LICENSE. Additional references for background are [Conde et al., preprint Table 6](https://arxiv.org/abs/1702.04621) and [Gottlieb et al., Theorem 6](https://arxiv.org/abs/2611.07981). Original text and data are CC BY 4.0, code Apache-2.0. Upstream materials retain their licences.
