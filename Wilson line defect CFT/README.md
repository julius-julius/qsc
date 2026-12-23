<!-- Date: 2026-12-23 -->
# QSC Solver for the Wilson line defect CFT in ${\cal N} = 4$ supersymmetric Yang-Mills theory
A numerical non-perturbative quantum spectral curve (QSC) solver and database of the scaling dimensions of the states on the supersymmetric Wilson line defect in planar ${\cal N} = 4$ supersymmetric Yang-Mills theory (SYM). It accompanies the paper *Quantum Spectral Curve for Generic States of the Wilson Line Defect CFT in ${\cal N} = 4$ Super-Yang-Mills* by Hegedűs, Julius and Sokolova (arXiv:2612.37661). The paper solves all 230 states on the line with bare dimension $\Delta_0 \leq 4$: perturbatively to three loops, and numerically up to $g = 2$, where $g \equiv \sqrt{\lambda}/4\pi$ and $\lambda$ is the 't Hooft coupling, that is up to $\lambda \sim 600$.

The solutions of the QSC are of two types, which differ in the behaviour of the functions ${\bf P}_a$ under the reflection $u \to -u$ of the spectral parameter. The functions ${\bf P}_a$ of a Type I state have a definite parity. Those of a Type II state do not, and the Type II states come in pairs with the same dimension, which we call doublets. The 230 states are described by 188 solutions: 146 states of Type I and 42 doublets of Type II.

## Structure of Sub-repository

This sub-repository has 4 directories: */core*, */run*, */data* and */seed*.

### */core*

This directory contains the ${\tt C++}$ code: *TypeI_core.cpp* for the states of Type I and *TypeII_core.cpp* for the doublets of Type II. Both programs run in parallel with OpenMP and use the arbitrary-precision library CLN.

The sub-directory */core/cln* contains *cln-1.3.7-threadsafe.tar.gz*, a copy of CLN 1.3.7 modified for use from several threads, and the note *cln_threadsafe.txt*, which describes the modification and its installation. See the section [The modified CLN library](#the-modified-cln-library) below.

### */run*

This directory contains the ${\tt Python}$ scripts that drive a numerical run: */run/TypeI* for the states of Type I and */run/TypeII* for the doublets of Type II. A run follows one solution from weak coupling to larger $g$. The driver builds the starting values, calls the program, and stores the solutions in */data/output*. The use of the scripts is described in the file *README.md* of this directory. The sub-directory */run/example* holds an example call of each program with its arguments and its expected output, described in the section [Execution](#execution) below.

### */data*

This directory contains 4 sub-directories: */numerical*, */perturbative*, */start* and */output*.

**The State ID**

At zero coupling several states can share the bare dimension $\Delta_0$, the label $S$ and the labels $(R_1,R_2)$. A state is therefore identified by its

$\texttt{State ID}: \quad {}_{\Delta_0}[S;R_1R_2;T]_{\mathtt{sol}}$

Here $T$ is the twist, the number of fundamental fields, or letters, in the state at zero coupling. A letter is a field together with the transverse derivatives $D_i$ that act on it; the derivatives $D_t$ along the line are not counted. The label $\mathtt{sol}$ is a multiplicity label, which numbers the states with the same $\Delta_0$, $S$, $(R_1,R_2)$ and $T$, where a doublet of Type II counts as one. For example, the insertion of $\Phi_\parallel$ has $\Delta_0 = 1$ and $T = 1$, and its $\texttt{State ID}$ is ${}_{1}[0;00;1]_{1}$.

A file name spells the $\texttt{State ID}$ as

`Delta0<Δ0>_S<S>_R1<R1>_R2<R2>_twist<T>_sol<sol>`

so that ${}_{1}[0;00;1]_{1}$ is *Delta01_S0_R10_R20_twist1_sol1*. A half-integer $\Delta_0$ is written as a fraction: $\Delta_0 = 5/2$ is *Delta05by2*, as in *Delta05by2_S1_R11_R20_twist2_sol1*.

The label $\mathtt{sol}$ numbers first the states of Type I and then the doublets of Type II, so that a $\texttt{State ID}$ identifies a solution without its type. For example, for $\Delta_0 = 3$, $S = 2$, $R_1 = R_2 = 0$ and $T = 2$ there are three states of Type I, *Delta03_S2_R10_R20_twist2_sol1* to *Delta03_S2_R10_R20_twist2_sol3*, and one doublet of Type II, *Delta03_S2_R10_R20_twist2_sol4*. The data of each type lie in their own sub-directory, *TypeI* or *TypeII*.

The twist of the two doublets with degenerating solutions, *Delta04_S0_R10_R21_twist4_sol16* and *Delta04_S0_R10_R21_twist4_sol17*, is not determined. The file names give both of them $T = 4$. The tables of the paper list the first as ${}_{4}[0;01;4]_{16}$ and the second as ${}_{4}[0;01;3]_{10}$, with the twists of the count at zero coupling.

***/numerical***

This sub-directory contains the numerical values of the scaling dimension $\Delta$ of all 188 solutions as functions of the coupling $g$, for $g \leq 2$: 146 solutions in */numerical/TypeI* and 42 in */numerical/TypeII*. Each solution has two files with the same content:

- `numerical_spectral_data_<State ID>.csv`, a text file with the header line `g,Delta,N0,sigma` and one line per value of the coupling. The coupling `g` is given exactly, as an integer or a fraction such as `1/400`, and the values of `g` increase from line to line. The meaning of the four columns is given below.
- `numerical_spectral_data_<State ID>.m`, a ${\tt Mathematica}$ file, to be loaded with `Get`. It defines `SpectralData` at the type and the six labels of the state, $\{\Delta_0, S, R_1, R_2, T, \mathtt{sol}\}$. Its value is a list of pairs $\{g, \Delta\}$, with $g$ exact. For example, the file *TypeI/numerical_spectral_data_Delta01_S0_R10_R20_twist1_sol1.m* defines `SpectralData["I", {1, 0, 0, 0, 1, 1}]`, and the file *TypeII/numerical_spectral_data_Delta05by2_S1_R11_R20_twist2_sol1.m* defines `SpectralData["II", {5/2, 1, 1, 0, 2, 1}]`.

The columns of the *.csv* files are:

- `g`: the coupling.
- `Delta`: the scaling dimension $\Delta$ at that coupling. It is printed with 40 significant digits, and these digits are **not** all significant: they are a formatting of the computed value, not a statement of its accuracy.
- `N0`: the truncation $N_0$ of the numerical solution from which the value of $\Delta$ is taken. It is the highest truncation at which a converged value was obtained at that coupling.
- `sigma`: the absolute difference between the value of $\Delta$ at that truncation and the value at the next lower truncation computed at the same coupling. It is empty when only one truncation was computed at that coupling.

The file */numerical/index.csv* lists the 188 solutions, one per line, with the columns `state,type,Delta0,S,R1,R2,T,sol,n_points,g_min,g_max`: the $\texttt{State ID}$ as in the file names, the type (`I` or `II`), the six labels, the number of points, and the smallest and the largest coupling of the data. Each solution has between 182 and 3593 points.

At the time of writing, the data of nine solutions end below $g = 2$, as their runs have not yet finished. Their files will be replaced when the runs finish:

| type | $\texttt{State ID}$ | file name | largest $g$ |
|---|---|---|---|
| I | ${}_{4}[2;01;3]_{2}$ | *Delta04_S2_R10_R21_twist3_sol2* | 1589481/819200 ≈ 1.9403 |
| I | ${}_{4}[2;01;3]_{8}$ | *Delta04_S2_R10_R21_twist3_sol8* | 12769/6400 ≈ 1.9952 |
| II | ${}_{4}[0;00;3]_{9}$ | *Delta04_S0_R10_R20_twist3_sol9* | 21009/12800 ≈ 1.6413 |
| II | ${}_{4}[2;00;3]_{12}$ | *Delta04_S2_R10_R20_twist3_sol12* | 8499/5120 ≈ 1.6600 |
| II | ${}_{4}[2;00;3]_{13}$ | *Delta04_S2_R10_R20_twist3_sol13* | 365559/204800 ≈ 1.7850 |
| II | ${}_{4}[2;00;3]_{14}$ | *Delta04_S2_R10_R20_twist3_sol14* | 3127/1600 ≈ 1.9544 |
| II | ${}_{4}[2;00;3]_{16}$ | *Delta04_S2_R10_R20_twist3_sol16* | 390311789/209715200 ≈ 1.8612 |
| II | ${}_{4}[2;01;3]_{15}$ | *Delta04_S2_R10_R21_twist3_sol15* | 3001/1600 ≈ 1.8756 |
| II | ${}_{4}[2;20;3]_{7}$ | *Delta04_S2_R12_R20_twist3_sol7* | 1493/800 ≈ 1.8663 |

***/perturbative***

This sub-directory contains the perturbative solutions, which initialise the numerical algorithm.

- */perturbative/TypeI* contains 146 files `perturbative_data_<State ID>.mx`, one for each state of Type I. Despite their extension they are text files, which ${\tt Mathematica}$ reads with `Get`. Each file defines a substitution list `Sl`, with numerical values of the coefficients `\[CapitalDelta]F[n]` ($n = 2, 4, 6$), `a[n]` and `cg[a, k, n]`, the functions `cg[tw][a, k]`, and the values of `R1`, `R2`, `long`, `nexpn` and `\[CapitalDelta]F[0]`.
- */perturbative/TypeII* contains 42 JSON files `perturbative_data_<State ID>.json`, one for each doublet of Type II. Forty of them are of one kind. Their top-level keys are `schema`, `state`, `date`, `quantum_numbers`, `nexpn`, `source`, `kernel`, `names_new`, `definitions`, `seed_quantum_numbers_checked`, `gaugeZerosTypeII`, `s4`, `s4_symbol`, `Delta`, `a`, `a0TypeIIExact`, `Sl`, `cg`, `Deltag` and `frompert_check`. Among them, `state` is the $\texttt{State ID}$ as in the file names, `quantum_numbers` holds the labels of the state, and `kernel` names the ${\tt Mathematica}$ version and the script that wrote the file; the file name in `source` carries an earlier number of the doublet. The files of the two doublets ${}_{4}[0;01;4]_{16}$ and ${}_{4}[0;01;4]_{17}$ (*perturbative_data_Delta04_S0_R10_R21_twist4_sol16.json* and *perturbative_data_Delta04_S0_R10_R21_twist4_sol17.json*) are of another kind. They hold the solution as an expansion in all powers of the coupling $g$, the odd powers included, up to the fifth order. Up to $g^4$ the coefficients are numbers, and the dimension is $\Delta = 4 + 12 g^2 - 48 g^4$. The fifth order still contains the free symbols `a[5]`, `cg[1, 1, 2]`, `cg[2, 1, 2]`, `cg[3, 3, 4]` and `cg[4, 3, 4]`, which the key `free_symbols` lists; the coefficient of $g^5$ in $\Delta$ depends on the last three. The top-level keys of these two files are `schema`, `state`, `state_generator`, `quantum_numbers`, `frame`, `odd`, `kernel`, `date`, `run`, `gauge_zeros`, `free_symbols`, `free_symbols_in_Sl`, `n_Sl`, `n_cg`, `chop`, `number_format`, `cg`, `Deltag` and `a`. The coefficients of $g^k$ in $\Delta$, for $k = 1, \dots, 5$, are in `Deltag`; the coefficients `cg[a, k, m]` are in `cg`, and `a[0]` to `a[5]` in `a`. Each value is a decimal string with every digit it carries, split into a constant and its monomials in the free symbols, as `number_format` describes. Six fields of the original exports, which held local paths and notes on the run, are left out.

***/start***

This sub-directory contains the files from which the runs of the two doublets ${}_{4}[0;01;4]_{16}$ and ${}_{4}[0;01;4]_{17}$ are started. For each of them */start/TypeII* contains two files. The file `start_<State ID>_g1by400_N016.json` holds the starting values of the first call of a run, at $g = 1/400$ and $N_0 = 16$. The file `perturbative_data_<State ID>.json` is a short file with the labels of the doublet and the first terms of $\Delta$ and of the gluing amplitude, which the driver reads first; it has the name of the file in */perturbative/TypeII* and holds none of the coefficients of the solution. The use of these files is described in */run/README.md*.

***/output***

This is the default directory where the outputs of the numerical runs get stored.

### */seed*

This directory will contain the ${\tt Mathematica}$ generator of the perturbative solutions. Until then, the perturbative data are in */data/perturbative*.

## Installation and Compilation

The first step is to install the requisite ${\tt C++}$ compiler and libraries and to compile the ${\tt C++}$ code in the */core* directory.

### Compilers and Packages

The following are needed:

- the `g++` compiler with OpenMP support;
- the GMP library;
- the modified CLN library of */core/cln* (see below);
- optionally, the memory allocator jemalloc, which the note *cln_threadsafe.txt* recommends for parallel runs.

The note *cln_threadsafe.txt* gives the details of the following four steps, which build and install the modified CLN library in the user's home directory. They assume a Linux system with GCC and GMP installed.

1. Unpack the tarball:

   `> tar xzf cln-1.3.7-threadsafe.tar.gz`

2. Configure and build the library:

   `> cd cln-1.3.7-threadsafe`

   `> ./configure --prefix=$HOME/local/cln-1.3.7-threadsafe`

   `> make -j4`

3. Run the test suite: all tests should pass.

   `> make check`

4. Install the library:

   `> make install`

Below, `<CLN>` stands for the install prefix, here `$HOME/local/cln-1.3.7-threadsafe`.

### Compilation

The programs that computed the data were compiled with lines of the following form, where `<SWITCHES>` stands for the compile switches of the table below.

`> g++ -std=c++11 -fopenmp -O3 <SWITCHES> -I<CLN>/include -L<CLN>/lib -Wl,-rpath,<CLN>/lib -o TypeI_exec.out TypeI_core.cpp -lcln -lgmp -ljemalloc`

`> g++ -std=c++11 -fopenmp -O2 <SWITCHES> -I<CLN>/include -L<CLN>/lib -Wl,-rpath,<CLN>/lib -o TypeII_exec.out TypeII_core.cpp -lcln -lgmp -ljemalloc`

If jemalloc is not available, omit `-ljemalloc`. Where only the runtime library of jemalloc is installed, for example the file */usr/lib/x86_64-linux-gnu/libjemalloc.so.2* without *libjemalloc.so*, the linker does not find `-ljemalloc`. In that case, give the full path of that file in place of `-ljemalloc`; the programs that computed the data were linked in this way. The number of threads is set at run time by the environment variable `OMP_NUM_THREADS`.

The data of */data/numerical* were computed with the following builds of the two programs:

| program | `<SWITCHES>` | used for |
|---|---|---|
| *TypeI_core.cpp* | `-DOPT_F4 -DOPT_F5 -DOPT_F6` | 132 states of Type I |
| *TypeI_core.cpp* | `-DOPT_F4 -DOPT_F5 -DOPT_F6 -DAMPX0` | the nine states of Type I ${}_{4}[0;03;4]_{1,\dots,4}$ and ${}_{4}[0;21;4]_{1,\dots,5}$ |
| *TypeII_core.cpp* | `-DPINSING -DAMPRULE -DTRACE -DCFULLCOPY -DOPT_F4 -DOPT_F5` | 38 doublets of Type II, all but the four below |
| *TypeII_core.cpp* | `-DAMPRULE -DTRACE -DCFULLCOPY -DOPT_F4 -DOPT_F5` | the doublets ${}_{4}[0;00;3]_{7}$ and ${}_{4}[0;00;3]_{8}$ |
| *TypeII_core.cpp* | `-DPINSING -DAMPRULE0 -DTRACE -DCFULLCOPY -DOPT_F4 -DOPT_F5` | the doublets ${}_{4}[0;01;4]_{16}$ and ${}_{4}[0;01;4]_{17}$ |

The switches do the following:

- `-DOPT_F4 -DOPT_F5 -DOPT_F6` (Type I): three rewrites of serial parts of the program.
- `-DAMPX0` (Type I): the gluing amplitude $\alpha$ is taken as the exact solution of the $n = 0$ equation of row 2, in place of the mean over the cut of four pointwise estimates.
- `-DPINSING` (Type II): at the level $m = n_0 = S + 1$ of the recursion for the large-$u$ coefficients of $Q_{a|i}$, the $4\times 4$ system is singular; one of its rows, which is redundant, is replaced by the condition that fixes one component of the solution to zero (the "pin").
- `-DAMPRULE` (Type II): the two gluing amplitudes are obtained by solving the $n = 0$ equations of rows $a = 3$ and $a = 2$ exactly, in place of a least-squares fit to the four $n = 0$ equations, and the $n = 0$ rows are taken out of the residual.
- `-DAMPRULE0` (Type II, only together with `-DPINSING`): the second gluing amplitude is set to zero and the first is taken from the $n = 0$ equation of row $a = 3$ alone.
- `-DTRACE` (Type II): only prints.
- `-DCFULLCOPY` (Type II): a one-line guard for odd $N_0$, which changes no number at even $N_0$.
- `-DOPT_F4 -DOPT_F5` (Type II): the rewrites `OPT_F4` and `OPT_F5` of the Type I program, ported to Type II; they change no number.

The five remaining states of Type I, ${}_{1}[0;00;1]_{1}$, ${}_{2}[0;00;2]_{1}$, ${}_{2}[0;01;2]_{2}$, ${}_{3}[0;01;3]_{1}$ and ${}_{3}[2;01;2]_{3}$, and parts of the data of the other solutions were computed with earlier serial versions of these programs.

## The modified CLN library

The tarball */core/cln/cln-1.3.7-threadsafe.tar.gz* is a modified copy of [CLN](https://www.ginac.de/CLN/) 1.3.7, the Class Library for Numbers. CLN is distributed under the GNU General Public License; its file *COPYING* is inside the tarball. The modification was made by Á. Hegedűs in November 2026, so that CLN can be used from several threads, and it is described in */core/cln/cln_threadsafe.txt*. It changes seven source files of the library. Each of them stands in the tarball beside its original, which carries the extension *.orig*.

The note ends with the following remark:

> Remark on Thread-Safety Coverage:
>  The thread-safe CLN library presented here has been tested exclusively 
> with our own numerical codes. While no data races were detected in those tests, a 
> comprehensive guarantee of thread-safety across all possible use cases would require 
> extensive testing with a much wider variety of program structures, data types, and 
> access patterns — testing that was beyond the scope of this work. We therefore neither 
> claim nor exclude full thread-safety in all conceivable usage scenarios. Users applying 
> this library in contexts significantly different from ours are advised to perform their 
> own validation.

## Execution

One call of a program computes one solution at one value of the coupling $g$ and one truncation. The program reads everything from the command line: the parameters of the numerical method, the labels of the state, the coupling, and the starting values of $\Delta$ and of the coefficients $c_{a,n}$ of the functions ${\bf P}_a$. From the starting values it performs Newton iterations, and at the end it prints the result once to standard output. Built with the switches of the table above, the Type I program writes nothing else. The Type II program, built with `-DTRACE`, also writes diagnostic lines to standard error.

### The arguments

The arguments of the Type I program are the following. The column "name" gives the name of the variable in *TypeI_core.cpp*, and the last column the value in the example call below.

| position | name | meaning | example |
|---|---|---|---|
| 1 | `pontossag` | the working precision, in decimal digits | 186 |
| 2 | `N0` | the truncation $N_0$ of the functions ${\bf P}_a$: the coefficients $c_{a,n}$ with $n = 0, \dots, N_0$ are kept, and $c_{a,n}$ multiplies $x^{-2n}$; in the notation of the paper, $\texttt{cutP} = 2N_0$ | 11 |
| 3 | `NCb` | the truncation of the large-$u$ expansion of $Q_{a\vert i}$, which is kept to the term $u^{-2\,\mathtt{NCb}}$ beyond its leading power; $\texttt{cutQai} = 2\,\mathtt{NCb}$ | 25 |
| 4 | `NIcutoff` | the number of steps of the pull-down: the expansion of $Q_{a\vert i}$ is evaluated at $u_k + i(\mathtt{NIcutoff} + \tfrac{1}{2})$ and brought down to $u_k + \tfrac{i}{2}$ in `NIcutoff` steps; $\texttt{QaiShift} = \mathtt{NIcutoff} + 1$ | 50 |
| 5 | `lc` | the number of Chebyshev nodes $u_k = -2g\cos(\pi(2k+1)/(2\,\mathtt{lc}))$, $k = 0, \dots, \mathtt{lc} - 1$, on the cut; the program raises it to $2N_0 + 4 + R_1 + R_2$ when it is smaller, so that 0 selects that value; $\texttt{nPoints}$ is `lc` after the raise | 0 (raised to 26) |
| 6 | `DH` | the step $10^{-\mathtt{DH}}$ of the finite differences that give the Jacobian of the Newton iteration | 30 |
| 7 | `precssf` | the bar on the residual, $\Vert E \Vert^2 < 10^{-\mathtt{precssf}}$, where $E$ is the vector of the differences between the coefficients $c_{a,n}$ and those that the gluing gives back | 64 |
| 8 | `precDelta` | the bar on the step: the change of $\Delta$ in the last iteration is smaller than $10^{-\mathtt{precDelta}}$ in absolute value | 36 |
| 9 | `maxiter` | the largest number of Newton iterations; the iteration stops when both bars are met, or after `maxiter` iterations | 8 |
| 10, 11, 12 | `S0`, `R1`, `R2` | the labels $S$, $R_1$ and $R_2$ of the state | 0, 0, 0 |
| 13 | `bareDelta` | the bare dimension $\Delta_0$ | 1 |
| 14, 15 | `multiplicity`, `multiplicitynew` | two labels, which the program only copies into its output | 2, 1 |
| 16 | `g` | the coupling $g$, as a decimal number | $1/10$, written `0.1000`… |
| 17 | `Delta0` | the starting value of $\Delta - \Delta_0$ (not of $\Delta_0$) | `0.03841366755`… |
| 18–29 | `c0` | the starting values of $c_{1,n}$, $n = 0, \dots, N_0$ | lines 18–29 of the example file |
| 30–41 | `c0` | the starting values of $c_{2,n}$ | lines 30–41 |
| 42–53 | `c0` | the starting values of $c_{3,n}$ | lines 42–53 |
| 54–65 | `c0` | the starting values of $c_{4,n}$ | lines 54–65 |

The arguments of the Type II program have the same order. They differ from those of Type I in the following positions; the other positions have the meaning given above.

| position | name | meaning | example |
|---|---|---|---|
| 2 | `N0` | the truncation $N_0$: the coefficients $c_{a,n}$ with $n = 0, \dots, N_0$ are kept, and $c_{a,n}$ multiplies $x^{-n}$ | 16 |
| 3 | `NCb` | the large-$u$ expansion of $Q_{a\vert i}$ is kept to the term $u^{-\mathtt{NCb}}$ beyond its leading power | 50 |
| 5 | `lc` | as for Type I, but raised to $N_0 + 4 + R_1 + R_2$ when it is smaller | 26 (not raised) |
| 7 | `precssf` | the bar on the squared norm of the vector $E$ of the equations, as for Type I; with the value $-300$ the bar is $10^{300}$, and the iteration stops on `precDelta` and `maxiter` alone | $-300$ |
| 13 | `twobareDelta` | twice the bare dimension, $2\Delta_0$ | 8 |
| 18–34, 35–51, 52–68, 69–85 | `c0` | the starting values of $c_{1,n}$, $c_{2,n}$, $c_{3,n}$ and $c_{4,n}$, $n = 0, \dots, N_0$ | lines 18–85 of the example file |
| 86 | `s4` | the sign $s_4 = \pm 1$ of the term $s_4\,\alpha_A \sinh(2\pi u)\, Q_2$ in the gluing of $Q_4$; $\alpha_A$ is the first gluing amplitude, which multiplies $\sinh(2\pi u)\, Q_1$ in the gluing of $Q_3$ | $-1$ |

The other values of the Type II example are 186, 100, 30, 32 and 20 at the positions 1, 4, 6, 8 and 9; $S = 4$ and $R_1 = R_2 = 0$; the labels 2 and 6 at the positions 14 and 15; $g = 91/800$, written `0.11375000`…; and the starting value `0.15170092774`… of $\Delta - \Delta_0$.

The number $M$ of starting values in each row of coefficients is not an argument. The program computes it from the number $A$ of arguments: $M = (A - 17)/4$ for Type I and $M = (A - 18)/4$ for Type II. Coefficients with $n \geq M$ start at zero, and values with $n > N_0$ are not used. In both examples $M = N_0 + 1$. The program multiplies the values of the rows $a = 3$ and $a = 4$ by $i$.

### Two example calls

The directory */run/example* holds the arguments of two calls, one argument per line, and their expected outputs:

- *TypeI_example_args.txt* and *TypeI_example_output.txt*: the state ${}_{1}[0;00;1]_{1}$ of Type I at $g = 1/10$ and $N_0 = 11$;
- *TypeII_example_args.txt* and *TypeII_example_output.txt*: the doublet ${}_{4}[4;00;2]_{6}$ of Type II at $g = 91/800$ and $N_0 = 16$.

After the compilation of the section [Compilation](#compilation), with `TypeI_exec.out` built with the switches of the first row of the table and `TypeII_exec.out` with those of the third row, the two calls are made from the directory */core* by

`> OMP_NUM_THREADS=4 ./TypeI_exec.out $(cat ../run/example/TypeI_example_args.txt) > ../data/output/TypeI_example.out`

`> cmp ../data/output/TypeI_example.out ../run/example/TypeI_example_output.txt`

`> OMP_NUM_THREADS=4 ./TypeII_exec.out $(cat ../run/example/TypeII_example_args.txt) > ../data/output/TypeII_example.out 2> ../data/output/TypeII_example.err`

`> cmp ../data/output/TypeII_example.out ../run/example/TypeII_example_output.txt`

The command `cmp` prints nothing when the two files are identical.

### The output

Each program prints one nested list in the syntax of ${\tt Mathematica}$. Its floating-point numbers are written as `mantissa*10^exponent`, and a complex number as `re+I*im`. The list has eleven entries:

1. the error code: 0 when the iteration stopped on the two bars `precssf` and `precDelta`, and 1 when the number of iterations reached `maxiter`, also when both bars were met in that last iteration; with the Type I switch `-DAMPX0` it is also 1 when the program could not solve for the gluing amplitude;
2. the coupling $g$;
3. the labels: `{{Δ0,S,R1,R2},{multiplicity,multiplicitynew}}` for Type I, and `{{2Δ0,S,R1,R2,s4,},{multiplicity,multiplicitynew}}` for Type II, with the comma after `s4` as printed;
4. $\Delta - \Delta_0$ at the solution;
5. the coefficients $c_{1,n}$, $n = 0, \dots, N_0$, at the solution, in the normalisation of the arguments;
6. the coefficients $c_{2,n}$, in the same way;
7. the coefficients $c_{3,n}$, with the factor $i$;
8. the coefficients $c_{4,n}$, with the factor $i$;
9. thirteen numbers: the number of iterations, $\Vert E \Vert^2$ at the end, the change of $\Delta$ in the last iteration in absolute value, `N0`, `NCb`, `NIcutoff`, `lc` after the raise, `DH`, `pontossag`, `precDelta`, `precssf`, `maxiter`, and `Evnorma`, the squared norm of the four coefficients of index $n = -1$ that the program computes back from the gluing;
10. for the starting values and after each iteration, the difference between the functions $Q_i$ at the nodes computed with `NIcutoff` and with `NIcutoff` − 1 steps of the pull-down;
11. for the starting values and after each iteration, the deviation of the gluing at the nodes from the gluing constants.

The program prints $\Delta - \Delta_0$, not $\Delta$. The value of $\Delta$ is therefore $\Delta_0$ plus the real part of entry 4, where $\Delta_0$ is the argument 13 for Type I and half the argument 13 for Type II. The imaginary part is small: $7.7 \times 10^{-180}$ in the Type I example and $5.0 \times 10^{-16}$ in the Type II example.

In the Type I example the program stops after 4 iterations with error code 0, and $\Delta = 1.038413668436300350105895118307\dots$. In the Type II example it stops after 6 iterations with error code 0, and $\Delta = 4.151700927747956814459101577714\dots$. Not all the printed digits are significant: as for the data of */data/numerical*, the accuracy is limited by the truncation. The data file of the state gives at $g = 1/10$ the value at the next truncation, $N_0 = 12$, which differs from the one above by $2.1 \times 10^{-24}$. The data file of the doublet gives at $g = 91/800$ the value of this call.

On standard error the Type II program writes, for the starting values and after each iteration, one line that begins with `TRACE`. It gives the number of the iteration, $\Vert E \Vert^2$, $\Delta$ itself and $\Delta - \Delta_0$. The switches `-DPINSING` and `-DAMPRULE` add lines that begin with `PINSING` and `AMPRULE`. The numbers on standard error carry the exponent marker of CLN: `2.59L-26` stands for $2.59 \times 10^{-26}$.

### Times of the example calls

We made the two example calls on a node with two AMD EPYC 7282 processors, each with 16 cores and two hardware threads per core, a maximum frequency of 2.8 GHz as the system reports it, with frequency boost enabled; during the runs we read about 3.19 GHz on the core of the program, and 131 794 772 kB (126 GiB) of memory. The system was Debian GNU/Linux 11 with Linux 5.10, g++ 10.2.1, glibc 2.31, GMP 6.2.1 and jemalloc 5.2.1. The programs were built as in the section [Compilation](#compilation), with jemalloc linked by the full path of its file.

The Type I call ran on four cores with two hardware threads each. In five runs on one thread it took between 48.3 s and 50.3 s; on four threads it took 31.6 s and on eight threads 26.3 s, in two runs each. The outputs at one, four and eight threads are identical to each other and to *TypeI_example_output.txt*. Times on one thread vary from run to run: for larger calls, up to $N_0 = 54$ at $g = 2$, ten runs of the same call differed by up to 10.4 % of their median, while runs on four and eight threads differed by at most 4 %. A build of the Type I program without jemalloc gives the same output and was between 1.1 % and 10.5 % slower in our runs.

The Type II call ran on two cores with two hardware threads each. It took 272.1 s on one thread and 120.4 s on four threads. The two outputs are identical to each other and to *TypeII_example_output.txt*.

The starting values of the two examples are those that the runs of the data used at these couplings. The ${\tt Python}$ scripts of */run* build such starting values, from the perturbative data at weak coupling and from the solutions at smaller $g$ after that, and drive a run in the coupling. They are described in */run/README.md*.
