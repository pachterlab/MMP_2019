"""Rebuild the clinical comparison solely from aggregate fold/test results."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'software/survival'))
from corrections import best_position

OUT = ROOT / 'checks'
COHORTS = ['LGG', 'GBM', 'LUAD', 'LUSC']


def select(table):
    """Splits 0-4 select the model. Split 5 is held out."""
    folds = table.loc[:, [0, 1, 2, 3, 4]]
    if not np.isfinite(folds).all(axis=1).any():
        return None
    return table.index[best_position(folds)]


def factor_grid(data, cohort, mode):
    part = data[(data.cohort == cohort) & (data['mode'] == mode)]
    assert len(part) == 24
    accepted = part.C.where(part.min_psi > .00005)
    np.testing.assert_allclose(accepted, part.accepted, equal_nan=True)
    return part.pivot(index='k', columns='split', values='accepted')


def comparison():
    pub = pd.read_csv(OUT / 'table2.csv').set_index(['cohort', 'family'])
    grid = pd.read_csv(OUT / 'grid.csv')
    high = pd.read_csv(OUT / 'grid14.csv')
    rows = []
    for n in COHORTS:
        def capture(family, orig, corrected, old_dimension):
            new_dimension = select(corrected)
            paper = pub.loc[(n, family)]
            score = corrected.loc[new_dimension, 5] if new_dimension else np.nan
            if not new_dimension:
                assert n == 'GBM' and family == 'FA'
                status = 'no complete candidate'
            elif n == 'LUAD' and family == 'FA':
                status = 'unchanged input'
            else:
                status = 'refit'
            rows.append([n, family, paper.test, old_dimension, orig.loc[old_dimension, 5],
                         corrected.loc[old_dimension, 5], new_dimension, score, status])

        original = factor_grid(grid, n, 'legacy')
        fa = factor_grid(grid, n, 'train') if n != 'LUAD' else original
        paper_dim = int(pub.loc[(n, 'FA')].description.split('=')[-1])
        capture('FA', original, fa, paper_dim)
        if n in ('LGG', 'LUSC'):
            check = factor_grid(high, n, 'train')
            k = select(fa)
            assert select(check) == k
            np.testing.assert_allclose(fa.loc[[k, paper_dim], 5], check.loc[[k, paper_dim], 5])

        def pca(suffix):
            df = pd.read_csv(OUT / (n + suffix + '.csv'))
            return df.pivot(index='dimension', columns='split', values='C')
        initial = pca('_as_coded' if n != 'LUAD' else '_multi')
        corrected = pca('_train')
        np.testing.assert_allclose(initial, corrected, atol=1e-12, rtol=0)
        old = select(initial.iloc[:3])
        assert old == int(pub.loc[(n, 'PCA')].description.split('=')[-1])
        capture('PCA', initial, corrected, old)
    df = pd.DataFrame(rows, columns=['cohort', 'method', 'paper_C', 'paper_dimension',
                                    'original_refit_C', 'fixed_same_dimension_C',
                                    'new_dimension', 'reselected_C', 'status'])
    df['new_dimension'] = df.new_dimension.astype('Int64')
    return df


def verify():
    # Validate the reconstructed historical comparisons against the PDF points.
    sets = [(pd.concat([pd.read_csv(OUT / (n + '_multi.csv')) for n in COHORTS]), 80, 4),
            (pd.read_csv(OUT / 'L1.csv'), 60, 4),
            (pd.read_csv(OUT / 'gold.csv').query("mode == 'legacy'").assign(model=11), 10, 2)]
    ref = pd.read_csv(OUT / 'table2.csv')
    for data, folds, tests in sets:
        cv = data[data.split < 5]
        assert len(cv) == folds
        np.testing.assert_allclose(cv.C, cv['plot'], atol=2e-6, rtol=0, equal_nan=False)
        pairs = data[data.split == 5].merge(ref, on=['cohort', 'model'], validate='one_to_one')
        assert len(pairs) == tests
        np.testing.assert_allclose(pairs.C, pairs.test, atol=.005, rtol=0)
    match = pd.read_csv(OUT / 'cv_match.csv')
    assert len(match) == 19
    np.testing.assert_allclose(match['mean'], match.bar, atol=.00501, rtol=0)
    np.testing.assert_allclose(match.sd_x, match.sd_y, atol=.00501, rtol=0)
    totals = pd.concat([pd.read_csv(OUT / (n + '_impute.csv')) for n in ['LGG', 'GBM', 'LUSC']])
    assert totals[['missing', 'observed_changed', 'changed_heldout', 'wrong_fill']].sum().tolist() == [5148, 308652, 83279, 4893]
    print('Verified 150 validation scores, 10 test scores, 19 CV summaries and imputation counts.')


if __name__ == '__main__':
    verify()
    df = comparison()
    dst = OUT / 'results.csv'
    if '--check' in sys.argv:
        pd.testing.assert_frame_equal(df, pd.read_csv(dst, dtype={'new_dimension': 'Int64'}),
                                      check_exact=False, rtol=1e-10, atol=1e-12)
    else:
        df.to_csv(dst, index=False, float_format='%.12g')
    print(df.round(4).to_string(index=False))
