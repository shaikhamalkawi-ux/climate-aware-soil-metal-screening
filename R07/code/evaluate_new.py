"""Run R06's fixed rank-transfer method on new frames and source sensitivity cohorts."""
from pathlib import Path
import sys,shutil
W=Path(__file__).resolve().parents[2];P=W/'R07';sys.path.insert(0,str(W/'R06/code'))
import run
run.D=P/'private';run.O=P/'results/new_transfer';run.O.mkdir(exist_ok=True)
shutil.copy2(W/'R06/private/GEMAS.csv',run.D/'GEMAS.csv')
run.external();run.checkpoint()
