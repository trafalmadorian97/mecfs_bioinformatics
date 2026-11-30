#!/usr/bin/env bash
# Heritability, then the DecodeME coloc screen; one runner at a time (shared info store).
cd /home/paiforsyth/src/traf/biostatistics
D=experiments/claude/decode_proteomics_survey
echo "=== heritability started $(date -Is) ===" > $D/h2.log
/usr/bin/time -v pixi r python -c "
from mecfs_bio.analysis.runner.default_runner import DEFAULT_RUNNER
from mecfs_bio.assets.gwas.decode_somascan.decode_somascan_database.hapmap3.hapmap3_decode_smp_heritability import HAPMAP_3_DECODE_SMP_HERITABILITY
DEFAULT_RUNNER.run([HAPMAP_3_DECODE_SMP_HERITABILITY], incremental_save=True)
" >> $D/h2.log 2>&1
echo "=== heritability exited $? $(date -Is) ===" | tee -a $D/h2.log
echo "=== coloc started $(date -Is) ===" > $D/coloc.log
/usr/bin/time -v pixi r python -m mecfs_bio.analysis.decode_somascan_coloc_analysis >> $D/coloc.log 2>&1
echo "=== coloc exited $? $(date -Is) ===" | tee -a $D/coloc.log
