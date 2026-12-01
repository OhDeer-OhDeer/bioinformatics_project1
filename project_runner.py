# where we perform the experiments and make plots
import exhaustive_search
import accelerated_search
import matplotlib.pyplot as plt
from Bio import SeqIO # install biopython with pip install biopython

# mini example
mini_query = "HEAGAWGHEE"
mini_db = ["PAWHEAE", "HEAGAWGHEE", "HEAGAWGHDE", "LLLVLLLAAA", "HEAGTWGHEE"]

# queries from database

queries = []
for record in SeqIO.parse("CS3824_P1_queries.fasta", "fasta"):
    queries.append(str(record.seq))
query = queries[0] # start with just one query, scale later

# the two provided databases
db1000 = []
for record in SeqIO.parse("CS3824_P1_database_1000.fasta", "fasta"):
    db1000.append(str(record.seq))

db5000 = []
for record in SeqIO.parse("CS3824_P1_database_5000.fasta", "fasta"):
    db5000.append(str(record.seq))

"""
print("Running exhaustive search")
exhaust_runtimes_1000 = []
exhaust_runtimes_5000 = []

for query in queries:
    time1 = exhaustive_search.run(query, db1000)
    exhaust_runtimes_1000.append(time1)

    #time2 = exhaustive_search.run(query, db5000)
    #exhaust_runtimes_5000.append(time2)

"""
print("")
print("Running accelerated search on k = 2, 3, 4, 5")

runtimes = []
cnd_counts = []
scores = []

#TODO: run on both databases
k_vals = [2, 3, 4, 5]
for k in k_vals:
    print("\nk=" + str(k))
    # set N, subject to change
    runtime, candidates, score = accelerated_search.run(k, 10, query, db1000)
    runtimes.append(runtime)
    cnd_counts.append(candidates)
    scores.append(score)
# Plot k vs runtime
plt.plot(k_vals, runtimes)
plt.show()
# Plot k vs number of candidate sequences
plt.plot(k_vals, cnd_counts)
plt.show()
# Plot k vs retrieval performance
plt.plot(k_vals, scores)
plt.show()

# Returns scores as good as 4 or 5
opt_k = 3

print("")
print("Accelerated search with varying N")

#TODO: run on both databases
scores = []
N_vals = range(1, 21)
for N in N_vals:
    run_metrics = accelerated_search.run(opt_k, N, query, db1000)
    scores.append(run_metrics[2]) # Just extract score information
# Plot candidate set-size N vs retrieval performance
plt.plot(N_vals, scores)
plt.show()

#TODO: required figures
# Search runtime versus k.
# Number of candidate sequences versus k.
# Retrieval performance versus k.
# Retrieval performance versus candidate-set size N.
# At least one example of a final Smith-Waterman alignment for a retrieved protein