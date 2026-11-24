# where we perform the experiments and make plots
import exhaustive_search
import accelerated_search
from Bio import SeqIO # install biopython with pip install biopython

# mini example
query = "HEAGAWGHEE" 
mini_db = ["PAWHEAE", "HEAGAWGHEE", "HEAGAWGHDE", "LLLVLLLAAA", "HEAGTWGHEE"]

# queries from database
queries = []

for record in SeqIO.parse("CS3824_P1_queries.fasta", "fasta"):
    queries.append(str(record.seq))

# the two provided databases
db1000 = []
for record in SeqIO.parse("CS3824_P1_queries.fasta", "fasta"):
    db1000.append(str(record.seq))

db5000 = []
for record in SeqIO.parse("CS3824_P1_queries.fasta", "fasta"):
    db5000.append(str(record.seq))


print("Running exhaustive search")
exhaust_runtimes_1000 = []
exhaust_runtimes_5000 = []

for query in queries:
    time1 = exhaustive_search.run(query, db1000)
    exhaust_runtimes_1000.append(time1)

    time2 = exhaustive_search.run(query, db5000)
    exhaust_runtimes_5000.append(time2)


print("")
print("Running accelerated search on k = 2, 3, 4")

runtimes = []

#TODO: run on both databases and on all queries
for k in range(2, 6):
    # set N, subject to change
    run = accelerated_search.run(k, 10, query, mini_db)
    runtimes.append(run)



#TODO: find optimal k or set a k to explore effect of varying N
opt_k = 0

print("")
print("Accelerated search with varying N")

#TODO: run on both databases and on all queries
max_N = len(db1000)

for N in range(1, max_N+1):
        accelerated_search.run(opt_k, N, query, mini_db)


#TODO: required figures
# Search runtime versus k.
# Number of candidate sequences versus k.
# Retrieval performance versus k.
# Retrieval performance versus candidate-set size N.
# At least one example of a final Smith-Waterman alignment for a retrieved protein