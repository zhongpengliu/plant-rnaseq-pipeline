"""Development only: real Snakemake with simulated analysis commands.

Run with a Python containing snakemake==9.25.1 and PyYAML.
Scientific statistics and real plots have independent R validation scripts.
"""
from pathlib import Path
import shutil
import unittest
import orchestration_smoke as orchestration


class Enrichment(unittest.TestCase):
    # Reuse the existing isolated 27-sample/72-contrast fixture, without inheriting its tests.
    setUp = orchestration.Workflow.setUp
    run_workflow = orchestration.Workflow.run_workflow
    tool_calls = orchestration.Workflow.tool_calls
    calls_of = orchestration.Workflow.calls_of
    hashes = orchestration.Workflow.hashes

    def configure(self, enabled=False):
        self.config['enrichment'] = dict(enabled=enabled, annotation_sources=['eggnog5', 'eggnog7'],
            comparisons=['LL_1_vs_NL_1', 'NL_1_vs_LL_1'], gene_padj_cutoff=0.05,
            min_abs_log2fc=1, p_adjust_cutoff=0.05, min_gs_size=10, max_gs_size=500, plot_top_n=20)

    def seed_inputs(self):
        """Only prior DE and annotation files exist: local mode must not schedule their producers."""
        for contrast in self.config['enrichment']['comparisons']:
            path = self.project / 'results/de/contrasts' / (contrast + '.tsv')
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text('gene_id\tlog2FoldChange\tpadj\ngene1\t1\t0.02\n')
        for source in ('eggnog5', 'eggnog7'):
            folder = self.project / 'results/annotations' / source / 'orgdb'
            (folder / 'R_Library').mkdir(parents=True)
            (folder / 'kegg_pathways.tsv').write_text('GID\tPathway\ngene1\tko00010\n')
        for sample in self.samples:
            for mate in (1, 2):
                (self.project / f'{sample}_{mate}.fq.gz').unlink()

    def science_hashes(self):
        return self.hashes('results/enrichment/**/*.tsv')

    def assert_only_new_r(self, calls, compute, plot):
        self.assertEqual(len(self.calls_of(calls, 'Rscript', 'run_enrichment.R')), compute)
        self.assertEqual(len(self.calls_of(calls, 'Rscript', 'plot_enrichment.R')), plot)
        for call in calls:
            self.assertTrue(call['tool'] == 'micromamba' or
                (call['tool'] == 'Rscript' and Path(call['args'][0]).name in
                 ('run_enrichment.R', 'plot_enrichment.R')), call)

    def test_local_mode_and_scoped_reruns(self):
        self.configure(enabled=False)
        self.seed_inputs()
        options = ('--enrichment-only', '--cores', '4')
        dry = self.run_workflow(*options, '--dry-run')
        self.assertIn('functional_enrichment', dry)
        self.assertFalse((self.project / 'results/enrichment').exists())
        before = len(self.tool_calls())
        self.run_workflow(*options)
        self.assert_only_new_r(self.tool_calls()[before:], 4, 4)
        self.assertIn('Nothing to be done', self.run_workflow(*options))
        roots = list((self.project / 'results/enrichment').glob('*/*'))
        self.assertEqual(len(roots), 4)
        self.assertEqual({p.name for p in roots}, set(self.config['enrichment']['comparisons']))
        for folder in roots:
            self.assertEqual(len(list(folder.rglob('*.tsv'))), 45)
            self.assertEqual(len(list(folder.rglob('*.pdf'))), 24)
        before_hash = self.science_hashes()
        for change in ('top_n', 'font', 'style_source'):
            if change == 'top_n': self.config['enrichment']['plot_top_n'] = 3
            elif change == 'font': self.config['plotting']['font_size'] = 10
            else:
                style = self.template / 'scripts/plot_style.R'
                style.write_text(style.read_text() + '\n# Development-only style change.\n')
            before = len(self.tool_calls())
            self.run_workflow(*options)
            self.assert_only_new_r(self.tool_calls()[before:], 0, 4)
            self.assertEqual(self.science_hashes(), before_hash)
        # Each scientific parameter is tracked independently from plotting settings.
        for key, value in (('gene_padj_cutoff', .01), ('min_abs_log2fc', 2),
                           ('p_adjust_cutoff', .01), ('min_gs_size', 2), ('max_gs_size', 400)):
            self.config['enrichment'][key] = value
            before = len(self.tool_calls())
            self.run_workflow(*options)
            self.assert_only_new_r(self.tool_calls()[before:], 4, 4)
        self.assertIn('Nothing to be done', self.run_workflow(*options))

    def test_plot_failure_preserves_tables_and_resumes_plots(self):
        self.configure()
        self.seed_inputs()
        self.run_workflow('--enrichment-only')
        before_hash = self.science_hashes()
        target = self.project / 'results/enrichment/eggnog5/LL_1_vs_NL_1/all/KEGG/dotplot.pdf'
        target.unlink()
        self.env['MOCK_FAIL_PLOT'] = 'plot_enrichment.R'
        failed = self.run_workflow('--enrichment-only', success=False)
        self.assertIn('MOCK_ENRICHMENT_PLOT_FAILURE', failed)
        self.assertEqual(self.science_hashes(), before_hash)
        self.env.pop('MOCK_FAIL_PLOT')
        before = len(self.tool_calls())
        self.run_workflow('--enrichment-only')
        self.assert_only_new_r(self.tool_calls()[before:], 0, 1)
        self.assertEqual(self.science_hashes(), before_hash)

    def test_missing_input_never_starts_raw_analysis(self):
        self.configure()
        self.seed_inputs()
        (self.project / 'results/de/contrasts/LL_1_vs_NL_1.tsv').unlink()
        before = len(self.tool_calls())
        error = self.run_workflow('--enrichment-only', success=False)
        self.assertIn('MissingInputException', error)
        self.assert_only_new_r(self.tool_calls()[before:], 0, 0)

    def test_full_pipeline_and_other_local_modes(self):
        self.configure(enabled=True)
        self.run_workflow('--cores', '8', '--memory-gb', '128')
        self.assertEqual(len(self.calls_of(self.tool_calls(), 'Rscript', 'run_enrichment.R')), 4)
        self.assertEqual(len(self.calls_of(self.tool_calls(), 'Rscript', 'plot_enrichment.R')), 4)
        shutil.rmtree(self.project / 'results/enrichment')
        for option in (('--orgdb-only', 'both'), ('--eggnog7-only',)):
            dry = self.run_workflow(*option, '--dry-run')
            self.assertNotIn('rule functional_enrichment', dry)
            self.assertNotIn('rule plot_enrichment', dry)
            self.assertIn('Nothing to be done', dry)
        self.config.pop('enrichment')
        self.assertIn('Nothing to be done', self.run_workflow('--cores', '8', '--memory-gb', '128', '--dry-run'))
        self.assertFalse((self.project / 'results/enrichment').exists())


if __name__ == '__main__':
    unittest.main(verbosity=2)
