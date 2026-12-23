<!-- Date: 2026-12-23 -->
# qsc
A numerical non-perturbative quantum spectral curve (QSC) solver and database of non-perturbative values of the scaling dimensions of states/operators of various examples of the AdS/CFT integrable system.

If you use the code for local operators for your project, please consider citing the paper of [Gromov, Hegedűs, Julius and Sokolova](https://arxiv.org/abs/2306.12379). If you use the code or the data for the Wilson line defect CFT, please consider citing the paper of Hegedűs, Julius and Sokolova, *Quantum Spectral Curve for Wilson Line Defect CFT in ${\cal N} = 4$ Super-Yang-Mills*, arXiv:2612.37661. In both cases, please also consider citing the original numerical solution of the QSC by [Gromov, Levkovich-Maslyuk and Sizov](https://arxiv.org/abs/1504.06640), and the first C++ implementation of the QSC numerical solution by [Hegedűs and Konczer](https://arxiv.org/abs/1604.02346).

## Structure of Repository

This repository has two sub-repositories:

- */local operators N4 SYM* contains the Fast QSC Solver for the spectral problem of local operators in planar ${\cal N} = 4$ supersymmetric Yang-Mills theory (SYM).
- */Wilson line defect CFT* contains the QSC solver for the states on the supersymmetric Wilson line defect in planar ${\cal N} = 4$ SYM, together with the perturbative and numerical data of all 230 states with bare dimension $\Delta_0 \leq 4$.

## Note

To flag any issues for debugging, please write to [Julius Julius](mailto:juliusjulius.1729@gmail.com). If you would like to publish your code or CFT-data for some example of the AdS/CFT integrable system, please write to [Julius Julius](mailto:juliusjulius.1729@gmail.com).
