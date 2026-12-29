"""18_birds_explore.py -- EXPLORATORY, after X2 was seen: large bird chromosomes only, and robust scale."""
import os, re; H = os.path.dirname(os.path.abspath(__file__)); s = open(H + "/16_birds.py").read()
s = s.replace('print("after", Y.shape)', 'Y = Y.loc[:, Y.median() > np.log(CUT)]; print("after", Y.shape, "units above", CUT)').replace("range(40)", "range(20)")
s = s.replace("bird_distance_curve.csv", "bird_distance_curve_large.csv").replace("bird_unit_log_lengths.csv", "bird_unit_log_lengths_large.csv").replace("x2_birds.json", "x2_birds_large_exploratory.json").replace("__file__", repr(H + "/16_birds.py"))
exec(compile(s, "16_large", "exec"), dict(CUT=2e7, __name__="x"))
