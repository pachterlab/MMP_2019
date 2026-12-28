"""Rebuild Table 2 from completed fits. Revised 2026-12-28 (see correction/)."""
from __future__ import division, print_function
import os

import click
import numpy as np
import pandas as pd

from corrections import best_position


def build_table(root_directory, gold_standard):
    outputs = [
        ('final_fit_results', 'model_selection_output_final.txt'),
        ('final_fit_results_cox', 'model_selection_output_coxfinal.txt'),
        ('final_fit_results_pca_cox', 'model_selection_output_pca_coxfinal.txt'),
        ('final_fit_results_cox_gs', 'model_selection_output_coxfinal.txt'),
    ]
    rows = []
    clinical = ['LGG', 'GBM', 'LUAD', 'LUSC']
    for cohort in clinical + ['SIM1', 'SIM2', 'SIM3', 'SIM4', 'SIM5']:
        base = os.path.join(root_directory, 'project_' + cohort, 'analysis')
        scores = pd.read_csv(os.path.join(base, 'model_selection.csv'), index_col=0)
        if scores.shape[0] < 11:
            raise ValueError('Incomplete model grid for ' + cohort)
        models = [best_position(scores.iloc[0:4, :]),
                  4 + best_position(scores.iloc[4:7, :]),
                  7 + best_position(scores.iloc[7:11, :])]
        if gold_standard and cohort in clinical:
            models.append(11)
        for model, (directory, filename) in zip(models, outputs):
            cv = scores.iloc[model].values.astype(float)
            with open(os.path.join(base, directory, filename)) as handle:
                # The last field is a one-element array. Previous fields can include commas.
                score = float(handle.readline().rsplit(',', 1)[-1].strip(' []\r\n'))
            rows.append([cohort, model, score, np.mean(cv), np.std(cv, ddof=0)])
    return pd.DataFrame(rows, columns=['Disease', 'Model no.', 'Test Set c-index',
                                      'CV c-index mean', 'CV c-index standard deviation'])


@click.command()
@click.option('--root_directory', prompt='The root directory of the project')
@click.option('--gold_standard', default=True, type=bool, prompt='Include clinical comparators?')
def make_table2(root_directory, gold_standard):
    table = build_table(root_directory, gold_standard)
    print(table)
    table.to_csv(os.path.join(root_directory, 'table2.txt'), index=False,
                 float_format='%.2f', sep='&')


if __name__ == '__main__':
    make_table2()
