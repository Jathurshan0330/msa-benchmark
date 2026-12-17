#!/bin/bash
# Waits for the BAliBASE run, then scores it and executes notebook 03.
cd /home/jp65/bioinfo_project/msa-benchmark
P=/home/jp65/miniconda3/envs/msa/bin/python
while kill -0 "$(cat logs/run_balibase.pid)" 2>/dev/null; do sleep 60; done
echo "run finished: $(date)"
cut -d, -f2,6 results/balibase/runs.csv | sort | uniq -c
$P src/score.py score-all --dataset balibase
cd notebooks && $P -m jupyter nbconvert --to notebook --execute --inplace \
    --ExecutePreprocessor.kernel_name=msa --ExecutePreprocessor.timeout=1800 03_balibase_analysis.ipynb
echo "notebook done (exit $?): $(date)"
