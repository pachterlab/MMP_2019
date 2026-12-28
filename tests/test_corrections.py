"""Exercise the patched functions offline, including both legacy simulation paths."""
from pathlib import Path
import sys
import tempfile
import textwrap
from types import SimpleNamespace
import unittest

import numpy as np
import pandas as pd

SRC = Path(__file__).resolve().parents[1] / "software/survival"
sys.path.insert(0, str(SRC))
from corrections import impute_rows, impute_split, best_position
from make_table2 import build_table


class Corrections(unittest.TestCase):
    def test_observed_cells_and_train_only(self):
        train = pd.DataFrame([[np.nan, 2, 4], [6, np.nan, 12], [11, 12, 13]],
                             index=list('abc'), columns=list('xyz'))
        held = pd.DataFrame([[np.nan, 500], [800, np.nan], [np.nan, 1]],
                            index=train.index, columns=list('uv'))
        a, b = impute_split(train, held)
        np.testing.assert_array_equal(a, [[3, 2, 4], [6, 9, 12], [11, 12, 13]])
        np.testing.assert_array_equal(b, [[3, 500], [800, 9], [12, 1]])
        self.assertTrue(b.columns.equals(held.columns))
        self.assertTrue(a.index.equals(train.index))
        self.assertEqual(train.isna().sum().sum(), 2)
        self.assertEqual(held.isna().sum().sum(), 3)
        with self.assertRaises(ValueError):
            impute_split(train, held.iloc[::-1])
        with self.assertRaises(ValueError):
            impute_split(train, train)
        with self.assertRaises(ValueError):
            impute_rows([[np.nan, 1]], [0])

    def test_rectangular_fixture(self):
        rng = np.random.default_rng(11)
        x = rng.normal(size=(27, 41))
        x[rng.random(x.shape) < .24] = np.nan
        y = impute_rows(x, np.arange(41) < 25)
        np.testing.assert_array_equal(y[~np.isnan(x)], x[~np.isnan(x)])
        for i, j in zip(*np.where(np.isnan(x))):
            self.assertAlmostEqual(y[i, j], np.nanmean(x[i, :25]))

    def test_position_in_original_grid_and_strict_nesting(self):
        self.assertEqual(best_position([[1, np.nan], [.5, .5], [.6, .7]]), 2)
        self.assertEqual(best_position([[.3, 1], [.4, .84], [.5, .72], [.56, .62]]), 3)
        self.assertEqual(best_position([[.6, .6], [.6, .6]]), 0)
        with self.assertRaises(ValueError):
            best_position([[1, np.nan], [np.inf, .2]])

    def test_both_simulators(self):
        src = (SRC / 'survival_funct_v1.py').read_text()
        for name in ('gen_data', 'gen_data_to_csv'):
            fn = src.split('def ' + name + '(', 1)[1].split('\ndef ', 1)[0]
            branch = fn.split('elif CEN:', 1)[1].split('tE = np.min', 1)[0]
            for flag in (False, True):
                calls = []
                def exponential(scale):
                    calls.append(('exponential', scale))
                def weibull(shape, loc, scale):
                    self.assertEqual((shape, loc), (.5, 0))
                    calls.append(('weibull', scale))
                ns = dict(np=SimpleNamespace(exp=np.exp, random=SimpleNamespace(exponential=exponential)),
                          scipy=SimpleNamespace(stats=SimpleNamespace(weibull_min=SimpleNamespace(rvs=weibull))),
                          paramt=[('event', (np.zeros((1, 2)), 2.), False),
                                  ('cindIC', (np.ones((1, 2)), 4.), False)],
                          Z=np.ones((2, 3)), sim_type=1, weibull=flag, weibull_c=.5)
                exec(textwrap.dedent(branch), ns)
                self.assertEqual([c[0] for c in calls],
                                 ['weibull' if flag else 'exponential', 'exponential'])
                np.testing.assert_allclose(calls[0][1], .5)
                np.testing.assert_allclose(calls[1][1], .25 * np.exp(-2))

    def test_table_export(self):
        with tempfile.TemporaryDirectory() as folder:
            clinical = ['LGG', 'GBM', 'LUAD', 'LUSC']
            for name in clinical + ['SIM%d' % i for i in range(1, 6)]:
                root = Path(folder) / ('project_' + name) / 'analysis'
                root.mkdir(parents=True)
                scores = np.arange(12 if name in clinical else 11)[:, None] / 20
                pd.DataFrame(np.tile(scores, (1, 5))).to_csv(root / 'model_selection.csv')
                for suffix, label in [('', ''), ('_cox', '_cox'), ('_pca_cox', '_pca_cox'),
                                      ('_cox_gs', '_cox')]:
                    path = root / ('final_fit_results' + suffix)
                    path.mkdir()
                    filename = 'model_selection_output' + (label or '_') + 'final.txt'
                    (path / filename).write_text('1, [False, 0], [0.528]\n')
            for include, count in [(False, 27), (True, 31)]:
                table = build_table(folder, include)
                self.assertEqual(len(table), count)
                self.assertEqual(list(table[table.Disease == 'LGG']['Model no.']),
                                 [3, 6, 10] + ([11] if include else []))
                self.assertTrue((table['Test Set c-index'] == .528).all())

    def test_legacy_integration(self):
        text = (SRC / 'survival_funct_v1.py').read_text()
        self.assertIn('impute_split(cv_train_data, cv_test_data)', text)
        self.assertIn('impute_split(train_data, test_data)', text)
        self.assertNotIn('nan_to_mean(', text + (SRC / 'cox_funct.py').read_text())
        self.assertIn('get_best(mod_sel.iloc[7:11, :])', (SRC / 'pipeline.py').read_text())


if __name__ == '__main__':
    unittest.main()
