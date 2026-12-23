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
# typeII_job.sbatch
# The slurm job of a Type II run: this template, filled in by make_job.py.
#
# Paper: A. Hegedus, J. Julius, N. S. Sokolova,
#   "Quantum Spectral Curve for Generic States of the Wilson Line Defect CFT in N=4 Super-Yang-Mills",
#   arXiv:2612.37661.
# See run/README.md for use.
#
# State @STATE@, build @ENGINE@ of the program, written by make_job.py on @MADE@.
#
# ORDER   Exit 0 when the run is STOPPED -> the thread count (exit 7 when it is not a positive integer) -> the hashes of the
#         source and of the program and the CLN library that the program loads (check_sha.sh; exit 7) -> a successor job is
#         submitted that starts when this job has ended -> the driver typeII_run.py with --resume -> the successor is
#         cancelled when the driver returns.  The successor therefore continues the run only when this job is killed, for
#         example at its time limit.
# LOCK    One driver per run folder: the driver holds state/lock.  The successor of a killed job finds the lock of the
#         ended job and takes it over (the rules are in the docstring of typeII_run.py); this script does not touch it.
# STOP    echo "<reason> $(date)" >> "@RUN@/state/STOPPED" ends the run before the next call of the program, and no later
#         job starts the driver.  To end it at once, cancel the queued successor and then this job; chain.log in the run
#         folder lists their numbers.  Remove STOPPED to continue the run.
# EXIT    0 the last coupling or the number of points is reached, another job runs this state, or STOPPED exists; 1 setup
#         or lock; 4 STOPPED found by the driver; 5 the run stalled; 7 refused by a check; 128 + n signal n.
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
  echo "(after review: rm \"$RUN/state/STOPPED\", then submit again)"
  exit 0
fi
if ! [[ "$OMP_NUM_THREADS" =~ ^[0-9]+$ ]] || [ "$((10#$OMP_NUM_THREADS))" -eq 0 ]; then
  echo "$(now) job ${SLURM_JOB_ID:--}: THREAD GUARD - OMP_NUM_THREADS '$OMP_NUM_THREADS' is not a positive integer - exit 7" | tee -a "$CHAIN"; exit 7
fi
ENGINE=@ENGINE@
. "$PKG/run/TypeII/slurm/check_sha.sh" || { echo "$(now) job ${SLURM_JOB_ID:--}: SHA GUARD - exit 7" | tee -a "$CHAIN"; exit 7; }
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
/usr/bin/python3 "$PKG/run/TypeII/typeII_run.py" --state @STATE@ --pkg "$PKG" --run-root "@RUNROOT@" --resume --engine @ENGINE@ @ARGS@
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
