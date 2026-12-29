from neoswga.core.utility import gini_exact, get_positional_gap_lengths
from neoswga.core.background_evenness import gini as bg_gini
import numpy as np
print("equal gaps", gini_exact([10,10,10,10]), bg_gini([10,10,10,10]))
print("one of four holds all", gini_exact([0,0,0,40]), bg_gini([0,0,0,40]), "expected (n-1)/n=0.75")
print("[1,2,3,4] expected 0.25:", gini_exact([1,2,3,4]), bg_gini([1,2,3,4]))
print("empty:", gini_exact([]), bg_gini([]))
print("linear gaps 100bp genome sites 10,20,30:", get_positional_gap_lengths([10,20,30], circular=False, seq_length=100))
print("circular gaps:", get_positional_gap_lengths([10,20,30], circular=True, seq_length=100))
# multi-record: two records of 50 concatenated, circular flag applies wrap across whole concat
print("one site per strand -> gaps:", get_positional_gap_lengths([5], circular=True, seq_length=100))
