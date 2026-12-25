"""check_ratio must catch the known bad archive rows, and leave good and undecidable ones alone (values from pscomppars, 2026-12-25)."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ratio_audit import check_ratio
T = [('TOI-4427 b, neighbour column copied', (0.1073, 13.09208946, 0.89, 1.86143353), 'suspect'),
     ('TOI-2049 b, radius in the ratio row', (1.49, 16.64533634, 3.2, 0.2275), 'suspect'),
     ('TOI-2578 b, good, grazing', (0.1073, 19.66055215, 1.64, 1.15116467), 'ok'),
     ('TOI-4458 b, good', (0.05804, 12.40834163, 1.96, 0.3368), 'ok'),
     ('K2-43 b, 0.66% deep', (0.043, 4.51, 0.5418, 0.664), 'suspect'),
     ('Kepler-1868 b, shallow, papers side with the ratio', (0.0512, 0.0421 / 0.009168, 1.0, 0.1954), 'off-but-shallow'),
     ('radii and depth disagree: no verdict', (0.10, 11.0, 1.0, 2.0), 'others-disagree'),
     ('no depth', (0.1073, 13.09, 0.89, None), None), ('zero radius', (0.1, 0, 0.89, 1.0), None)]
bad = [(n, got) for n, a, want in T if (got := check_ratio(*a)[0]) != want]
print('test_ratio_audit', 'FAIL ' + repr(bad) if bad else f'PASS ({len(T)} cases)'); sys.exit(bool(bad))
