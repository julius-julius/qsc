<!-- Date: 2026-12-22 -->
# /run

This directory contains the ${\tt Python}$ scripts that drive a numerical run. A run follows one solution of the QSC from weak coupling to a larger value of the coupling $g$. The scripts call the programs of */core*, whose compilation, arguments and output are described in the main *README.md*.

## Structure of the directory

- */run/TypeI* and */run/TypeII* hold the scripts for the states of Type I and for the doublets of Type II.
- */run/example* holds an example call of each program, described in the section Execution of the main *README.md*.
- *SHA256SUMS.txt* lists the SHA-256 hashes of *TypeI_core.cpp* and *TypeII_core.cpp*.

The directories */run/TypeI* and */run/TypeII* contain the following files, where `X` stands for `I` or `II`:

| file | what it is |
|---|---|
| *typeX_run.py* | the driver of a run: it builds the starting values, calls the program, tests and stores the result, and chooses the next value of $g$ |
| *typeX_point.py* | one call of the program at one value of $g$ and one truncation $N_0$ |
| *typeX_seed.py* | the construction of the starting values, from the perturbative data or from the solutions at other values of $g$ |
| *typeX_layout.py* | the form in which a solution is stored, and its conversion to the arguments of the program |
| *typeX_db.py* | the stored solutions of a run: their list, and their export to a ${\tt Mathematica}$ file |
| *typeX_status.py* | the state of a run on one screen |
| *mma_text.py* | a reader of ${\tt Mathematica}$ text files, the same in both directories |
| *typeII_run_odd.py* | in */run/TypeII* only: the driver of a run for the two doublets whose perturbative solution contains odd powers of $g$ |
| *typeII_seed_odd.py* | in */run/TypeII* only: the construction of the starting values for that driver |
| *slurm/make_job.py* | the script that writes a job file for the job scheduler slurm |
| *slurm/typeX_job.sbatch* | the template of the job file |
| *slurm/check_sha.sh* | the checks that a job makes before it starts the driver |

Each ${\tt Python}$ file begins with a description of what it does. For the driver, this description contains all the options, the rules by which it chooses the starting values, the step in $g$ and the truncation, and the exit codes.

## Requirements

The scripts need Python 3 with its standard library alone; we used Python 3.9. A slurm job calls `/usr/bin/python3`. The scripts also need the compiled programs in the directory */core*, under the following names:

| program | row of the table of builds in the main *README.md* | option of the scripts |
|---|---|---|
| *TypeI_exec.out* | first | `--engine standard` (the default for Type I) |
| *TypeI_exec_ampx0.out* | second | `--engine ampx0` |
| *TypeII_exec.out* | third | `--engine pinamp` (the default for Type II) |
| *TypeII_exec_amp.out* | fourth | `--engine amp` |
| *TypeII_exec_pin0.out* | fifth | `--engine pin0` |

Each program is compiled by the line of the section Compilation of the main *README.md*, with the switches of its row and with its name after `-o`. Only the programs that are used have to be compiled.

After the compilation, the hash of each program is recorded by a line of the following form, run from the directory */core*:

`> sha256sum TypeI_exec.out > TypeI_exec.out.sha256`

`> sha256sum TypeI_exec_ampx0.out > TypeI_exec_ampx0.out.sha256`

`> sha256sum TypeII_exec.out > TypeII_exec.out.sha256`

`> sha256sum TypeII_exec_amp.out > TypeII_exec_amp.out.sha256`

`> sha256sum TypeII_exec_pin0.out > TypeII_exec_pin0.out.sha256`

The scripts refuse a program whose hash is not recorded or differs from the recorded one, and a source file that differs from *SHA256SUMS.txt*. After a new compilation the hash has to be recorded again.

A slurm job also checks that the program loads the modified CLN library. It expects the library under the install prefix `$HOME/local/cln-1.3.7-threadsafe` of the main *README.md*. If the library is installed elsewhere, set the environment variable `CLN_PREFIX` to its install prefix before you submit the job. When the driver is called directly, this check is not made.

## A first run

The following line, run from the directory */run/TypeI*, computes the state ${}_{1}[0;00;1]_{1}$ of Type I at $g = 1/400$ and $g = 1/200$, starting from its file in */data/perturbative/TypeI*:

`> OMP_NUM_THREADS=4 python3 typeI_run.py --state Delta01_S0_R10_R20_twist1_sol1 --g0 1/400 --dg 1/400 --N0 11 --probe-every 8 --probe-glue 1e-20 --thin-route probe --parse-timeout 120 --timeout 7200 --gmax 1/200`

The following line, run from the directory */run/TypeII*, computes the doublet ${}_{4}[4;00;2]_{6}$ of Type II at $g = 1/400$, starting from its file in */data/perturbative/TypeII*:

`> OMP_NUM_THREADS=4 python3 typeII_run.py --state Delta04_S4_R10_R20_twist2_sol6 --precDelta 32 --maxiter 20 --g0 1/400 --dg 1/400 --dg-max 1/50 --good 1/20 --N0 16 --prec 186 --DH 30 --precssf -300 --lc-rule offset --NCb 50 --NI 100 --shift-tol 32 --probe-every 8 --probe-tol 1e-13 --probe-glue 1e40 --glue-accept 1e40 --thin-route probe --inter-order 8 --pert-max 1/100 --timeout 28800 --gmax 1/400`

Here `--g0` is the first value of $g$, `--dg` the first step and `--gmax` the last value. The couplings are given exactly, as integers or fractions. The number of threads of the program is set by `OMP_NUM_THREADS`.

Apart from `--gmax`, these are the options with which we started the runs of these two solutions. The default values of the driver are not the options of our runs, and other solutions may need other options.

With the additional option `--dry-run` the driver makes its checks, prints the arguments of the next call, and ends without a call.

## The output of a run

A run writes into the directory `/data/output/TypeI/<State ID>` or `/data/output/TypeII/<State ID>`, which has three sub-directories:

- *data* holds the solutions, in one file `bank_<State ID>_N0<N0>.jsonl` for each truncation $N_0$. Each line of the file is a JSON object. A line with `"type": "bank"` is a solution: `g` is the coupling, an integer or a fraction such as `"1/400"`, `N0` is the truncation, and `Delta` is the scaling dimension $\Delta$ itself, as a decimal string. The field `vec` holds $\Delta$ and all the coefficients of the solution, and `rec` holds the arguments and the output of the call. If a coupling occurs in several such lines, the last one counts. A line with `"type": "annotate"` holds the result of a test of the truncation at the coupling `g`: `dDelta_probe` is the change of $\Delta$ from $N_0$ to the larger truncation `probe_N0`, which is $N_0 + 1$ for Type I and $N_0 + 2$ for Type II.
- *logs* holds the file `<State ID>_run.log`, with one line for every decision of the driver, and the record and the output of every call of the program.
- *state* holds *status.json*, from which a run is continued, the file *lock* while a driver works on the run, and the file *STOPPED* when the run has ended.

The state of a run is printed by

`> python3 typeI_status.py --state Delta01_S0_R10_R20_twist1_sol1`

and, once there is a run, the state of all runs by the same script with `--all` in place of `--state <State ID>`. The stored solutions are listed by

`> python3 typeI_db.py list --run ../../data/output/TypeI/Delta01_S0_R10_R20_twist1_sol1`

The same script with `export` in place of `list` writes them to a ${\tt Mathematica}$ file.

## Continuing a run

When the next value of $g$ lies above `--gmax`, the driver ends with exit code 0 and writes the reason into the file *state/STOPPED*. As long as this file exists, no further call is made. To go on to larger $g$, move the file aside and call the driver again with a larger `--gmax` and with `--resume`. For the first example above:

`> mv ../../data/output/TypeI/Delta01_S0_R10_R20_twist1_sol1/state/STOPPED ../../data/output/TypeI/Delta01_S0_R10_R20_twist1_sol1/state/STOPPED.1`

`> OMP_NUM_THREADS=4 python3 typeI_run.py --state Delta01_S0_R10_R20_twist1_sol1 --resume --g0 1/400 --dg 1/400 --N0 11 --probe-every 8 --probe-glue 1e-20 --thin-route probe --parse-timeout 120 --timeout 7200 --gmax 1/50`

With `--resume` the driver takes the next value of $g$, the step, `N0`, `NI` and `NCb` from *status.json*, whatever the line says. All the other options are taken from the line, so they have to be given again. Without `--resume` the driver refuses a directory that already contains a run.

The driver also writes *STOPPED* when the run ends by failures, with exit code 5, for example after four failed steps in a row. In that case look at the last lines of the log before you go on in the same way, if necessary with other options.

A run is interrupted by Ctrl-C, which also ends the call in progress; the unfinished call is lost, and the run is continued with `--resume`. To end a run before its next call, create the file *STOPPED* by hand:

`> echo "stopped by hand" >> ../../data/output/TypeI/Delta01_S0_R10_R20_twist1_sol1/state/STOPPED`

### The lock

While a driver works on a run, the file *state/lock* holds the name of its machine, the number of its process and the number of its slurm job, or `-` outside slurm. A second driver for the same run does not start. The driver removes the lock when it ends, also after Ctrl-C. If the driver is killed with `kill -9`, or if the machine goes down, the lock stays behind.

Without slurm, the next driver does not remove such a lock. It ends with exit code 1 and a message that contains the words `STALE LOCK`. Then proceed as follows:

1. Read the name of the machine and the number of the process:

   `> cat ../../data/output/TypeI/Delta01_S0_R10_R20_twist1_sol1/state/lock`

2. On this machine, check that neither the driver nor a program that it started is still running:

   `> ps ax | grep -E 'typeI_run|TypeI_exec'`

   The line of the command `grep` itself does not count, and neither do the lines of other runs, whose `--state` differs.

3. If none is running, move the lock aside and call the driver again with `--resume`:

   `> mv ../../data/output/TypeI/Delta01_S0_R10_R20_twist1_sol1/state/lock ../../data/output/TypeI/Delta01_S0_R10_R20_twist1_sol1/state/lock.old`

If the message says instead that a driver is already running here, the process still exists, and the lock must stay.

Under slurm, the driver asks slurm about the job that is named in the lock. If this job is running, the driver ends with exit code 0. If it has ended, the driver takes the lock over by itself. If the answer remains unclear, for example because the node of the job has failed or does not respond, the driver ends with exit code 1 and says why. In this case check by `squeue -j <job>`, `scontrol show job <job>` and `sinfo -n <machine>` that the job has ended and that none of its processes can still be running on its node. Then move the lock aside as in step 3 and submit the job again.

## Runs under slurm

On a cluster with the job scheduler slurm, the script *make_job.py* writes the job file of a run. For example, from the directory */run/TypeI*, with the name of a partition of the cluster in place of `<partition>`:

`> python3 slurm/make_job.py --state Delta01_S0_R10_R20_twist1_sol1 --partition <partition> --cpus 4 --mem 4000M --time 02:00:00 --args "--g0 1/400 --dg 1/400 --N0 11 --probe-every 8 --probe-glue 1e-20 --thin-route probe --parse-timeout 120 --timeout 7200 --gmax 1/8"`

The options of the driver stand in `--args`, and `--cpus` is the number of cores of the job and the number of threads of the program. The script prints the path of the job file, `w_<State ID>.sbatch` in the directory */data/output/TypeI/jobs*, and the command `sbatch` that submits it. The output of the jobs is written into the same directory.

The job does the following:

1. It ends at once if the file *state/STOPPED* exists.
2. It checks the number of threads, the hashes of the source file and of the program, and the CLN library, and ends with exit code 7 if a check fails.
3. It submits a second job, its successor, which can start only after the first job has ended.
4. It calls the driver with `--resume`, which begins a new run or continues the existing one.
5. When the driver returns, the job cancels the successor.

If the job is killed, for example at its time limit, the successor remains and continues the run. In this way a run goes on from job to job until the driver ends it.

To end a run by hand, first create the file *state/STOPPED* as above, and then cancel the successor and the running job with `scancel`. Their numbers are in the file *chain.log* in the directory of the run. To continue a run beyond its `--gmax`, move *STOPPED* aside, write a new job file with a larger `--gmax` and with the additional option `--force`, which overwrites the old one, and submit it. If the job ends at once and its output says that *STOPPED* exists although it was moved, the node did not see the change yet: submit the job again.

The script *make_job.py* of */run/TypeII* is used in the same way, with the options of *typeII_run.py* in `--args`.

## The two doublets with odd powers of the coupling

The perturbative solutions of the doublets ${}_{4}[0;01;4]_{16}$ and ${}_{4}[0;01;4]_{17}$ are expansions in all powers of $g$, the odd ones included. These doublets are run with the driver *typeII_run_odd.py* of */run/TypeII* and with the program *TypeII_exec_pin0.out*. The driver needs three files for each doublet:

- `perturbative_data_<State ID>.json` in */data/perturbative/TypeII* holds the expansion. It is given by the option `--odd-export`.
- `start_<State ID>_g1by400_N016.json` in */data/start/TypeII* holds the starting values of the first call, at $g = 1/400$ and $N_0 = 16$. They are the terms of the expansion that do not contain its free symbols (see the main *README.md*), evaluated at this coupling. The file is given by the option `--start-file`.
- `perturbative_data_<State ID>.json` in */data/start/TypeII* is a short file with the labels of the doublet and the first terms of $\Delta$ and of the gluing amplitude. It holds none of the coefficients of the solution. The driver finds it by its name.

The following line, run from the directory */run/TypeII*, computes the doublet ${}_{4}[0;01;4]_{16}$ at $g = 1/400$:

`> OMP_NUM_THREADS=4 python3 typeII_run_odd.py --state Delta04_S0_R10_R21_twist4_sol16 --engine pin0 --odd-export ../../data/perturbative/TypeII/perturbative_data_Delta04_S0_R10_R21_twist4_sol16.json --start-file ../../data/start/TypeII/start_Delta04_S0_R10_R21_twist4_sol16_g1by400_N016.json --precDelta 32 --maxiter 20 --g0 1/400 --dg 1/400 --dg-max 1/50 --good 1/20 --N0 16 --prec 186 --DH 30 --precssf -300 --lc-rule offset --NCb 50 --NI 100 --shift-tol 32 --probe-every 8 --probe-tol 1e-13 --probe-glue 1e40 --glue-accept 1e40 --thin-route probe --inter-order 8 --pert-max 1/100 --timeout 28800 --gmax 1/400`

The same line with `sol17` in place of `sol16` in its three places computes the doublet ${}_{4}[0;01;4]_{17}$. The first call is made with the values of the start file. The starting values of every later point are built by the driver, from the stored solutions and from the expansion.

Apart from `--gmax` and `--start-file`, these are the options with which we started the runs of the two doublets. In our runs the first points, at the couplings $g = 1/400, 2/400, \dots$, were computed one by one, each from a start file of its own, before the driver continued from the stored solutions. We checked for the first doublet, at the couplings up to $g = 11/400$, that a run started as above gives the values of */data/numerical* in all the digits given there.

The run is continued to larger $g$ as described in the section [Continuing a run](#continuing-a-run), with `--resume`, a larger `--gmax`, and the same `--odd-export` and `--start-file`.

Under slurm, the job file is written by *make_job.py*, here from the directory */run/TypeII*:

`> python3 slurm/make_job.py --state Delta04_S0_R10_R21_twist4_sol16 --engine pin0 --partition <partition> --cpus 4 --mem 8000M --time 04:00:00 --args "--odd-export ../../data/perturbative/TypeII/perturbative_data_Delta04_S0_R10_R21_twist4_sol16.json --start-file ../../data/start/TypeII/start_Delta04_S0_R10_R21_twist4_sol16_g1by400_N016.json --precDelta 32 --maxiter 20 --g0 1/400 --dg 1/400 --dg-max 1/50 --good 1/20 --N0 16 --prec 186 --DH 30 --precssf -300 --lc-rule offset --NCb 50 --NI 100 --shift-tol 32 --probe-every 8 --probe-tol 1e-13 --probe-glue 1e40 --glue-accept 1e40 --thin-route probe --inter-order 8 --pert-max 1/100 --timeout 28800 --gmax 1/40"`

The job file calls the driver *typeII_run.py*. After every call of *make_job.py*, and before the job is submitted, this name has to be replaced in it:

`> sed -i 's/typeII_run\.py/typeII_run_odd.py/' ../../data/output/TypeII/jobs/w_Delta04_S0_R10_R21_twist4_sol16.sbatch`

The paths in `--args` are relative, so that the job has to be submitted from the directory */run/TypeII*.

## Limits

- The two doublets ${}_{4}[0;01;4]_{16}$ and ${}_{4}[0;01;4]_{17}$ need the driver *typeII_run_odd.py*, as described in the section above. The driver *typeII_run.py* does not read their perturbative data.
- The nine states of Type I in the second row of the table of builds need the option `--engine ampx0`, the two doublets of Type II in its fourth row need `--engine amp`, and the two in its fifth row need `--engine pin0`. Under slurm this is an option of *make_job.py* and does not stand inside `--args`.
- The options `--start-bank`, `--start-g` and `--start-rows` of the driver start a run from a file of solutions in place of the perturbative data. Such files are not part of this repository.
- In the log and in the messages, "engine" stands for the program, "bank" for a stored solution and "seed" for the file with the perturbative data. The short tags in square brackets label the rule of the driver that wrote the line.
