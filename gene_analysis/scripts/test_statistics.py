"""Run with python scripts/test_statistics.py from gene_analysis/."""
import unittest
import numpy as np
import pandas as pd
from make_figures import bh, nominal_p, DERIVED, NM
from pathlib import Path

class StatisticalRegression(unittest.TestCase):
    def test_bh_known_values_and_original_order(self):
        p = pd.Series([.01,.04,.03,.002], index=['b','c','a','d'])
        q = bh(p)
        self.assertEqual(list(q.index), list(p.index))
        np.testing.assert_allclose(q, [.02,.04,.04,.008], atol=1e-14)

    def test_saved_primary_table_reproduces_stats(self):
        delta = pd.read_csv(Path(DERIVED)/f'{NM}_perCancer_delta.csv',index_col=0)
        summary = pd.read_csv(Path(DERIVED)/f'{NM}_stats_summary.csv').set_index('gene')
        p = nominal_p(delta)
        np.testing.assert_allclose(p, summary.loc[p.index,'wilcoxon_p_nominal'],rtol=1e-12)
        self.assertAlmostEqual(p['MET'], 6.618559235521194e-5, places=13)
        self.assertAlmostEqual(p['CDCP1'], .0006687678396701813, places=13)

if __name__ == '__main__':
    unittest.main()
