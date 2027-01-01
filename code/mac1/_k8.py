"""Rank-eight displacement fits over the six folds, for Table 1's overfitting row."""
import os; os.environ["KW"]="8"; os.environ["KB"]="3"
import bf
for k in range(6):
    print("fold",k,flush=True); bf.run4((0,k))
print("DONE")
