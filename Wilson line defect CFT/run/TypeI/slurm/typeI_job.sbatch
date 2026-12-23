#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=@CPUS@
#SBATCH --mem=@MEM@
#SBATCH --partition=@PART@
#SBATCH --requeue
#SBATCH --time=@TIME@
#SBATCH --job-name=@JOBNAME@
#SBATCH --output="@RUNROOT@/jobs/%x-%j.out"
# Date: 2026-12-23
# typeI_job.sbatch
# The slurm job of the run of the state @STATE@, written by make_job.py (@MADE@).
#
# Paper: A. Hegedus, J. Julius, N. S. Sokolova,
#   "Quantum Spectral Curve for Generic States of the Wilson Line Defect CFT in N=4 Super-Yang-Mills",
#   arXiv:2612.37661.
# See run/README.md for use.
#
# ORDER   1. When the file state/STOPPED exists in the run folder, the job ends (exit 0) and the driver is not run.
#         2. The number of threads, the program, its source and its CLN library are checked (check_sha.sh; exit 7).
#         3. A successor job is submitted, with the memory, time limit, name and partition of this one.  It waits
#            until this job has ended.
#         4. The driver typeI_run.py runs with --resume.
#         5. When the driver returns, with any exit code, the successor is cancelled.  It runs only when this job is
#            killed, for example at its time limit, and it then continues the run.
# CORES   @CPUS@ for this job and its successor; the program takes the number of threads from OMP_NUM_THREADS.
# LOCK    state/lock in the run folder keeps a second driver out.  This file never touches it: the driver decides
#         whether the lock of a killed job is taken over (typeI_run.py, LOCK).
# STOP    To end the run: echo "<reason> $(date)" >> "@RUN@/state/STOPPED" ; then
#         cancel the waiting successor and the running job, whose ids are in "@RUN@/chain.log".
#         STOPPED comes first, since a successor left in the queue would continue the run.
# PATHS   All paths are absolute.  slurm runs a copy of this file; the successor is submitted from the file itself, SELF.
# EXIT    0 the last coupling or --max-points reached, another job runs this state, or STOPPED   1 setup or lock
#         4 STOPPED found by the driver   5 stalled   7 a check failed   128+n signal n
PKG="@PKG@"
RUN="@RUN@"
SELF="@SELF@"
mkdir -p "$RUN"; CHAIN="$RUN/chain.log"
export LC_ALL=C
now() { date '+%Y-%m-%d %H:%M:%S'; }
if [ -n "${SLURM_JOB_ID:-}" ]; then OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-}; else OMP_NUM_THREADS=@CPUS@; fi
export OMP_NUM_THREADS
echo "JOB START $(now) host $(hostname) job ${SLURM_JOB_ID:--} state @STATE@ run $RUN OMP_NUM_THREADS ${OMP_NUM_THREADS:-<empty>}"
if [ -f "$RUN/state/STOPPED" ]; then
  echo "$(now) job ${SLURM_JOB_ID:--}: $RUN/state/STOPPED exists - the driver is not run (exit 0):" | tee -a "$CHAIN"
  cat "$RUN/state/STOPPED"
  echo "(after review: rm '$RUN/state/STOPPED', then submit again)"
  exit 0
fi
ENGINE=@ENGINE@
if ! [[ "$OMP_NUM_THREADS" =~ ^[0-9]+$ ]] || [ "$((10#$OMP_NUM_THREADS))" -eq 0 ]; then
  echo "$(now) job ${SLURM_JOB_ID:--}: THREAD GUARD - OMP_NUM_THREADS '$OMP_NUM_THREADS' is not a positive integer - exit 7" | tee -a "$CHAIN"; exit 7
fi
. "$PKG/run/TypeI/slurm/check_sha.sh" || { echo "$(now) job ${SLURM_JOB_ID:--}: SHA GUARD - exit 7" | tee -a "$CHAIN"; exit 7; }
SUCC=""
if [ -n "${SLURM_JOB_ID:-}" ]; then
  FB=""
  S_MEM=${SLURM_MEM_PER_NODE:-};   [ -n "$S_MEM" ]  || { S_MEM=@MEMMB@;     FB="$FB mem"; }
  S_TIME=$(squeue -h -j "$SLURM_JOB_ID" -o %l 2>/dev/null | head -1 | tr -d '[:space:]')
                                   [ -n "$S_TIME" ] || { S_TIME=@TIME@;     FB="$FB time"; }
  S_NAME=${SLURM_JOB_NAME:-};      [ -n "$S_NAME" ] || { S_NAME=@JOBNAME@;  FB="$FB name"; }
  S_PART=${SLURM_JOB_PARTITION:-}; [ -n "$S_PART" ] || { S_PART=@PART@;     FB="$FB partition"; }
  SUBOUT=$(sbatch --parsable --dependency=afterany:"$SLURM_JOB_ID" --cpus-per-task=@CPUS@ --mem="${S_MEM}M" \
             --time="$S_TIME" --job-name="$S_NAME" --partition="$S_PART" "$SELF" 2>&1)
  SUCC=$(echo "$SUBOUT" | tail -1 | cut -d';' -f1 | tr -d '[:space:]')
  case "$SUCC" in
    ''|*[!0-9]*) echo "$(now) CHAIN successor submission FAILED from job $SLURM_JOB_ID: $SUBOUT" | tee -a "$CHAIN"; SUCC="" ;;
    *) echo "$(now) CHAIN job $SLURM_JOB_ID on $(hostname): successor $SUCC submitted (afterany; mem ${S_MEM}M time $S_TIME name $S_NAME partition $S_PART${FB:+; placeholder:$FB})" | tee -a "$CHAIN" ;;
  esac
else
  echo "not inside a slurm job: no successor submitted"
fi
/usr/bin/python3 "$PKG/run/TypeI/typeI_run.py" --state @STATE@ --pkg "$PKG" --run-root "@RUNROOT@" --resume @ARGS@
RC=$?
echo "$(now) DRIVER EXIT $RC (job ${SLURM_JOB_ID:--}; 0 gmax/max-points/other job, 1 setup/lock, 4 STOPPED, 5 stalled, 7 guard)" | tee -a "$CHAIN"
if [ -n "$SUCC" ]; then
  if scancel "$SUCC" 2>/dev/null; then
    echo "$(now) CHAIN successor $SUCC cancelled: the driver of job $SLURM_JOB_ID returned (rc $RC)" | tee -a "$CHAIN"
  else
    echo "$(now) CHAIN successor $SUCC could NOT be cancelled after rc $RC - check squeue" | tee -a "$CHAIN"
  fi
fi
echo "JOB END $(now) rc $RC"
exit $RC
