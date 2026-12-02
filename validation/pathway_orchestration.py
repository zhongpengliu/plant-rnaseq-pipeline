"""Development only: real Snakemake scheduling with explicitly simulated analysis tools."""
from pathlib import Path
import unittest
import enrichment_orchestration as enrichment


class Pathways(unittest.TestCase):
    setUp = enrichment.Enrichment.setUp
    run_workflow = enrichment.Enrichment.run_workflow
    tool_calls = enrichment.Enrichment.tool_calls
    calls_of = enrichment.Enrichment.calls_of
    hashes = enrichment.Enrichment.hashes
    seed_inputs = enrichment.Enrichment.seed_inputs

    def configure(self, enabled=False, manual=False):
        enrichment.Enrichment.configure(self, enabled=False)
        self.config['pathway_visualization'] = dict(enabled=enabled, pathways=['ko00010'] if manual else [],
            top_n=5, heatmap_genes='differential', kegg_cache='cache with spaces')

    def seed(self, manual=False):
        self.seed_inputs()
        (self.project / 'results/de/deseq2_dataset.rds').write_text('MOCK MODEL ONLY\n')
        if not manual:
            for source in self.config['enrichment']['annotation_sources']:
                for contrast in self.config['enrichment']['comparisons']:
                    path = self.project / f'results/enrichment/{source}/{contrast}/all/KEGG/significant.tsv'
                    path.parent.mkdir(parents=True, exist_ok=True)
                    path.write_text('ID\tp.adjust\np00010\t0.01\n')

    def assert_calls(self, calls, compute, plot):
        self.assertEqual(len(self.calls_of(calls, 'Rscript', 'prepare_pathways.R')), compute)
        self.assertEqual(len(self.calls_of(calls, 'Rscript', 'plot_pathways.R')), plot)
        for call in calls:
            self.assertTrue(call['tool'] == 'micromamba' or (call['tool'] == 'Rscript' and
                Path(call['args'][0]).name in ('prepare_pathways.R', 'plot_pathways.R')), call)

    def test_local_scope_resume_style_and_selection(self):
        self.configure()
        self.seed()
        options = ('--pathway-only', '--cores', '4')
        dry = self.run_workflow(*options, '--dry-run')
        self.assertIn('pathway_data', dry)
        self.assertFalse((self.project / 'results/pathways').exists())
        before = len(self.tool_calls())
        self.run_workflow(*options)
        self.assert_calls(self.tool_calls()[before:], 4, 4)
        self.assertEqual(len(list((self.project / 'results/pathways').glob('*/*/summary.tsv'))), 4)
        self.assertIn('Nothing to be done', self.run_workflow(*options))
        original = self.hashes('results/pathways/*/*/*.tsv')
        for change in ('font', 'style', 'cache'):
            if change == 'font': self.config['plotting']['font_size'] = 10
            elif change == 'style':
                path = self.template / 'scripts/plot_style.R'
                path.write_text(path.read_text() + '\n# TEST ONLY\n')
            else: self.config['pathway_visualization']['kegg_cache'] = 'another cache with spaces'
            before = len(self.tool_calls())
            self.run_workflow(*options)
            self.assert_calls(self.tool_calls()[before:], 0, 4)
            self.assertEqual(original, self.hashes('results/pathways/*/*/*.tsv'))
        for key, value in (('top_n', 2), ('heatmap_genes', 'all'), ('pathways', ['00010', 'map00020'])):
            self.config['pathway_visualization'][key] = value
            before = len(self.tool_calls())
            self.run_workflow(*options)
            self.assert_calls(self.tool_calls()[before:], 4, 4)
        before = len(self.tool_calls())
        self.config['enrichment']['min_abs_log2fc'] = 2
        self.run_workflow(*options)
        self.assert_calls(self.tool_calls()[before:], 4, 4)
        self.assertIn('Nothing to be done', self.run_workflow(*options))

    def test_manual_needs_no_enrichment_and_missing_model_stops(self):
        self.configure(manual=True)
        self.seed(manual=True)
        self.assertFalse((self.project / 'results/enrichment').exists())
        before = len(self.tool_calls())
        self.run_workflow('--pathway-only')
        self.assert_calls(self.tool_calls()[before:], 4, 4)
        (self.project / 'results/de/deseq2_dataset.rds').unlink()
        for path in (self.project / 'results/pathways').glob('*/*/summary.tsv'): path.unlink()
        before = len(self.tool_calls())
        error = self.run_workflow('--pathway-only', success=False)
        self.assertIn('MissingInputException', error)
        self.assert_calls(self.tool_calls()[before:], 0, 0)

    def test_plot_failure_preserves_data(self):
        self.configure()
        self.seed()
        self.run_workflow('--pathway-only')
        (self.project / 'results/pathways/eggnog5/LL_1_vs_NL_1/plot_status.tsv').unlink()
        original = self.hashes('results/pathways/*/*/*.tsv')
        self.env['MOCK_FAIL_PLOT'] = 'plot_pathways.R'
        error = self.run_workflow('--pathway-only', success=False)
        self.assertIn('MOCK_PATHWAY_PLOT_FAILURE', error)
        self.assertEqual(original, self.hashes('results/pathways/*/*/*.tsv'))
        self.env.pop('MOCK_FAIL_PLOT')
        before = len(self.tool_calls())
        self.run_workflow('--pathway-only')
        self.assert_calls(self.tool_calls()[before:], 0, 1)

    def test_full_auto_adds_enrichment_without_changing_other_modes(self):
        self.configure(enabled=True)
        self.run_workflow('--cores', '8', '--memory-gb', '128')
        self.assertEqual(len(self.calls_of(self.tool_calls(), 'Rscript', 'prepare_pathways.R')), 4)
        self.assertEqual(len(self.calls_of(self.tool_calls(), 'Rscript', 'run_enrichment.R')), 4)
        self.assertFalse(self.calls_of(self.tool_calls(), 'Rscript', 'plot_enrichment.R'))
        self.assertIn('Nothing to be done', self.run_workflow('--cores', '8', '--memory-gb', '128'))
        for options in (('--orgdb-only', 'both'), ('--eggnog7-only',), ('--venn-only',)):
            dry = self.run_workflow(*options, '--dry-run')
            self.assertNotIn('rule pathway_data', dry)
            self.assertNotIn('rule plot_pathways', dry)
        self.config.pop('pathway_visualization')
        self.assertIn('Nothing to be done', self.run_workflow('--dry-run'))


if __name__ == '__main__':
    unittest.main()
