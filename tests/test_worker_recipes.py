"""Exercise local stand-ins for the version-checked scripts, without submitting any jobs."""
import hashlib
import itertools
import os
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from tools import slurm_fastq_worker as worker

# Deliberately small, synthetic recipes. No copied cluster scripts or data.
SAMPLE = '''#!/bin/bash
source /test/scripts/env.sh
s=$1
wait "$raw_pid"
wait "$clean_pid"
  bamCoverage -b "$bam" -o "$s.bw" --normalizeUsing CPM --exactScaling > coverage.log 2>&1
'''
DOWNSTREAM = '''#!/bin/bash
source /test/workflow/r2/env.sh
for set in with_IgG without_IgG; do
  for s in "$T" "$C"; do
    macs3 callpeak "${args[@]}" -f BAMPE -g hs -q 0.05
    echo one.narrowPeak two.narrowPeak three.narrowPeak
    computeMatrix -S "$T.bw" "results/samples/$C/signal/$C.bw" --samplesLabel "$T" "$C"
    plotHeatmap --zLabel CPM --plotTitle "CPM 信号" --outFileName "results/CPM_output.pdf"
  done
done
'''
PACKAGE = '''sets = ("with_IgG", "without_IgG")
for s,role,control in ((t,"target",c),(c,"IgG","")):
    sample_rows.append((s,role,control,"test","ref",None))
assert meta["sample_labels"] == [t,c]
assert bins == [0,120,240]
list(enumerate((t,c)))
assert len(rows_at(out/"peak_qc.tsv"))==4
CPM_output = "./CPM/file.CPM.json"
summary = ["# title", f"目标文库 {t}；同批 IgG 对照 {c}。每组一份完整双端文库。",
           "peaks across both sets", "轨道按CPM归一化", "q ≤ 0.05。", "在峰顶附近 200 bp"]
'''
RECIPES = {
    'scripts/sample.sh': SAMPLE,
    'workflow/r2/downstream.sh': DOWNSTREAM,
    'workflow/r2/package.py': PACKAGE,
    'workflow/r2/motif_input.py': 'offset = int(row[9])\nfile = "track.narrowPeak"\n',
    'workflow/r2/annotation.R': 'sets <- c("with_IgG","without_IgG")\n',
}


class WorkerRecipeTest(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name).resolve()
        self.source = self.root / 'source'
        hashes = {}
        for name, content in RECIPES.items():
            path = self.source / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(content.encode())
            hashes[name] = hashlib.sha256(content.encode()).hexdigest()
        guard = patch.dict(worker.RECIPES, hashes, clear=True)
        guard.start()
        self.addCleanup(guard.stop)

    def test_all_32_plans_generate_the_selected_steps_and_only_the_selected_steps(self):
        choices = itertools.product(('fastq', 'bam'), (True, False), ('broad', 'narrow'),
                                    ('remove', 'mark'), ('Spike-in', 'CPM'))
        for i, (source, paired, peak, dup, norm) in enumerate(choices):
            job = self.root / str(i)
            stage = worker.PAIRED_BAM if paired and source == 'bam' else source
            counts = {'test': 20000, 'ctrl': 5000} if paired else {'test': 20000}
            plan = dict(stage=stage, target='test', control='ctrl' if paired else '',
                        batch='E1', reference='hg38_noalt', control_batch='E2' if paired else '',
                        control_data='project/ctrl' if paired else '', peak_mode=peak,
                        duplicate_mode=dup, normalization=norm, spikein_fragments=counts if norm == 'Spike-in' else {})
            plan['peak_setting_revision'] = worker.processing_revision(plan)
            with self.subTest(stage=stage, paired=paired, peak=peak, duplicate=dup, unit=norm):
                worker.prepare_recipes(job, self.source, plan)
                version = job / 'workflow/r2'
                for code in version.iterdir():
                    if code.suffix == '.py':
                        compile(code.read_text(), code.name, 'exec')
                    bash = os.environ.get('CUTTAG_TEST_BASH') or shutil.which('bash')
                    if code.suffix == '.sh' and bash:
                        subprocess.run([bash, '-n'], input=code.read_bytes(), check=True)
                main = (version / 'sample.sh').read_text()
                self.assertNotIn('source /test', main)
                self.assertEqual(main.count('bash workflow/r2/host-'), 1)
                self.assertEqual('BAM_INPUT' in main, stage == 'bam')
                self.assertNotIn('bamCoverage ', main)
                self.assertEqual((version / 'sample-bam.sh').exists(), stage == worker.PAIRED_BAM)
                if stage == worker.PAIRED_BAM:
                    self.assertIn('bash workflow/r2/host-', (version / 'sample-bam.sh').read_text())
                self.assertEqual((version / 'host-ctrl.sh').exists(), paired)
                for sid, n in counts.items():
                    host = (version / f'host-{sid}.sh').read_text()
                    self.assertEqual('markdup -c -s -r ' in host, dup == 'remove')
                    self.assertEqual('--normalizeUsing CPM' in host, norm == 'CPM')
                    self.assertEqual(f'--normalizeUsing None --scaleFactor {10000/n:g} ' in host, norm == 'Spike-in')
                downstream = (version / 'downstream.sh').read_text()
                self.assertEqual('--broad --broad-cutoff 0.10' in downstream, peak == 'broad')
                self.assertEqual(' "$C"' in downstream, paired)
                self.assertEqual('for set in with_IgG ' in downstream, paired)
                self.assertIn(f'--zLabel {norm} --plotTitle "{norm} 信号"', downstream)
                self.assertIn('results/CPM_output.pdf', downstream)
                self.assertEqual('int(row[9])' in (version / 'motif_input.py').read_text(), peak != 'broad')
                package = (version / 'package.py').read_text()
                self.assertIn('CPM_output = "./CPM/file.CPM.json"', package)
                self.assertIn('轨道按' + norm + '归一化', package)
                self.assertEqual('本次未使用 IgG' in package, not paired)
                self.assertEqual('复用历史双端比对' in package, stage == 'bam')
                self.assertEqual('使用宽峰' in package, peak == 'broad')
        for name, content in RECIPES.items():
            self.assertEqual((self.source / name).read_bytes(), content.encode())

    def test_rejects_changed_source_or_multi_command_coverage_line(self):
        (self.source / 'scripts/sample.sh').write_text(SAMPLE + '# changed\n')
        with self.assertRaisesRegex(ValueError, '流程版本'):
            worker.prepare_recipes(self.root / 'run', self.source, dict(stage='fastq'))
        for script in (SAMPLE*2, SAMPLE.replace('CPM', 'RPGC'), SAMPLE.rstrip() + ' && next',
                       SAMPLE.rstrip() + ' \\\n --other', SAMPLE.rstrip() + '; echo ok'):
            with self.subTest(script=script), self.assertRaisesRegex(ValueError, '覆盖轨道'):
                worker.apply_host_recipe(script)
