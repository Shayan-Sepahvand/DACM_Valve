<p align="center">
  <img src="assets/banner.png" alt="Illustrative banner for the dual-arm aerial valve manipulation research" width="100%">
</p>

# Valve Turning for Dual-Arm Tendon-Driven Aerial Continuum Manipulators

**Shayan Sepahvand · Farhad Aghili · Farrokh Janabi-Sharifi**

*Mechanism and Machine Theory*, Volume 232 (2026), Article 106706 — available online 30 November 2026.

[![Paper DOI](https://img.shields.io/badge/Paper-10.1016%2Fj.mechmachtheory.2026.106706-087e8b)](https://doi.org/10.1016/j.mechmachtheory.2026.106706)
[![Repository](https://img.shields.io/badge/Repository-Research%20showcase-14283e)](#repository-scope)
[![Citation](https://img.shields.io/badge/Citation-BibTeX-d39749)](#citation)

[Overview](#overview) · [Framework](#research-framework) · [Results](#simulation-results) · [Hardware](#hardware-validation) · [Video](#demonstration-video) · [Citation](#citation)

## Overview

This research explores bimanual physical interaction with a valve using a multirotor carrying two tendon-driven continuum arms (DTD-ACM). Flexible arms introduce both opportunities for compliant contact and challenges associated with the coupling of the aerial platform and the deformable manipulators.

The work investigates a unified approach to coupled rigid–soft dynamics and coordinated motion and contact-force control, supported by numerical studies and a custom hardware demonstration.

### Main contributions

- Strain-based Cosserat-rod modeling on SE(3) for the coupled rigid–soft multibody system.
- Optimization-based task-space inverse dynamics for coordinated dual-tip motion.
- PI-augmented admittance control for grip-force regulation and hybrid position/force control for the manipulation task.
- Evaluation through model benchmarking, controller comparisons, disturbance sensitivity studies, and a physical prototype.

## Research framework

<p align="center"><img src="assets/research_framework.png" alt="Conceptual overview of pre-grasp, grip-force regulation, and hybrid position/force research stages" width="100%"></p>

The study considers coordinated approach, force regulation during contact, and a hybrid position/force manipulation phase. The illustration is an editorial summary of Section 4, rather than an implementation or flight procedure.

## Simulation results

### Force-tracking performance

<p align="center"><img src="assets/force_benchmark.png" alt="Grouped bar chart comparing force RMSE for the proposed and baseline controllers in the two simulated cases" width="100%"></p>

| Case | Stage | Proposed RMSE (N) | Baseline RMSE (N) | Reduction |
|:---|:---|---:|---:|---:|
| A | Admittance | 0.0192 | 0.0357 | 46.2% |
| A | Turning | 0.0413 | 0.0465 | 11.2% |
| B | Admittance | 0.0308 | 0.0923 | 66.6% |
| B | Turning | 0.0606 | 0.2438 | 75.1% |

*Source: Table 4. Percentage reductions calculated relative to the baseline from published rounded values.* The proposed controller achieved lower force errors in every reported case; the baseline generally achieved lower position errors, except in the Case B turning stage.

### Dynamic-model computation time

<p align="center"><img src="assets/model_benchmark.png" alt="Bar chart comparing median and 95th percentile execution times for the proposed model and constant-curvature baseline" width="100%"></p>

| Metric | Strain-based model | Constant-curvature baseline |
|:---|---:|---:|
| Median | **0.558 ms** | 8.580 ms |
| 95th percentile | **0.742 ms** | 9.036 ms |
| Mean | **0.667 ms** | 35.306 ms |

*Source: Table 5. Benchmark over 100 independent states, with three repetitions per state.* The reported median execution time is approximately **15.4× lower** in ratio terms (baseline/proposed). This is a model computation benchmark, not an end-to-end control-loop latency measurement.

### Robustness studies

| Study | Reported observation |
|:---|:---|
| Controller parameter sensitivity | Force tracking depends strongly on the admittance parameters. |
| Valve geometry irregularities | Force regulation recovered after the tested local and continuous geometric perturbations. |
| Valve localization noise | The turning stage was more sensitive to localization noise than the admittance stage. |
| Wind disturbances | Stronger simulated disturbances increased tracking deviations and reduced sticking probability. |

These observations summarize Sections 5.4–5.7. They are specific to the reported simulations and are not general operational guarantees.

## Hardware validation

The physical study used a custom dual-arm aerial continuum manipulator and a cylindrical surrogate for the valve. The paper presents the prototype in Fig. 13, experimental snapshots in Fig. 14, and trajectory and estimated force results in Fig. 15.

| Reported experimental quantity | Value |
|:---|---:|
| Trial duration | 75 s |
| Surrogate diameter | 10 cm |
| Prescribed normal force per arm | 1.5 N |
| Commanded rotation | 45° |

The contact forces were **estimated indirectly** from a calibrated relationship between motor-current measurements and tip forces. The rotation value is the commanded motion, not an independently measured valve-angle accuracy result. The hardware study and simulation benchmarks are distinct evaluations.

## Demonstration video

An author-provided demonstration video and preview image will be added when available. No recording is currently included.

See [media/README.md](media/README.md) for the reserved media location. Until then, consult the [published article](https://doi.org/10.1016/j.mechmachtheory.2026.106706) for experimental illustrations.

## Repository scope

This repository is a **documentation and visualization companion** to the publication. It intentionally does not distribute source code, controllers, simulation models, datasets, or executable artifacts. The graphics in `assets/` are newly prepared summary illustrations and charts based on the published results. They are not screenshots of the publisher's figures or independently reproduced simulations.

The publisher's PDF and figures are not redistributed here. Rights to research materials and any subsequently uploaded photographs or videos remain with their respective rights holders; no open-source license is asserted by this repository. The published article states that data are available on request.

## Citation

If you refer to this work, please cite the journal article:

```bibtex
@article{Sepahvand2026ValveTurning,
  author  = {Sepahvand, Shayan and Aghili, Farhad and Janabi-Sharifi, Farrokh},
  title   = {Valve turning for dual-arm tendon-driven aerial continuum manipulators},
  journal = {Mechanism and Machine Theory},
  volume  = {232},
  pages   = {106706},
  year    = {2026},
  doi     = {10.1016/j.mechmachtheory.2026.106706}
}
```

[Publisher article](https://doi.org/10.1016/j.mechmachtheory.2026.106706) · [Download BibTeX](CITATION.bib)

## Acknowledgments

The published work acknowledges financial support from the National Research Council Canada (AI4L-128-1) and the Natural Sciences and Engineering Research Council of Canada (2023-05542 and Discovery Grant 2017-06764).
