# where we perform the experiments and make plots
import exhaustive_search
import accelerated_search
import matplotlib.pyplot as plt
from Bio import SeqIO # install biopython with pip install biopython

plt.rcParams.update({'font.size': 30})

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

plt.rcParams.update({'font.size': 30})

#TODO: run on both databases
for db in [db1000, db5000]:
    runtimes = []
    cnd_counts = []
    scores = []

    k_vals = [2, 3, 4, 5]
    for k in k_vals:
        print("\nk=" + str(k))
        # set N, subject to change
        runtime, candidates, score = accelerated_search.run(k, 5, query, db)
        runtimes.append(runtime)
        cnd_counts.append(candidates)
        scores.append(score)
    # Plot k vs runtime
    plt.subplot(221)
    plt.plot(k_vals, runtimes, linewidth=1)
    plt.axis((2, 5, 0, 2.5))
    plt.xlabel("k")
    plt.ylabel("runtime (seconds)")
    plt.title("Runtime vs k", fontsize=40)
    # Plot k vs number of candidate sequences
    plt.subplot(222)
    plt.plot(k_vals, cnd_counts, linewidth=1.5)
    plt.axis((2, 5, 0, 6000))
    plt.xlabel("k")
    plt.ylabel("number of candidates")
    plt.title("Number of Candidate Sequences vs k", fontsize=40)
    # Plot k vs retrieval performance
    plt.subplot(223)
    plt.plot(k_vals, scores, linewidth=2)
    plt.axis((2, 5, 0, 600))
    plt.xlabel("k")
    plt.ylabel("average score of top N=5 candidates")
    plt.title("Retrieval Performance vs k", fontsize=40)

    # Returns scores as good as 4 or 5
    opt_k = 3

    print("")
    print("Accelerated search with varying N")

    #TODO: run on both databases
    scores = []
    N_vals = range(1, 21)
    for N in N_vals:
        print("\nN=" + str(N))
        run_metrics = accelerated_search.run(opt_k, N, query, db)
        scores.append(run_metrics[2]) # Just extract score information
    # Plot candidate set-size N vs retrieval performance
    plt.subplot(224)
    plt.plot(N_vals, scores, linewidth=3)
    plt.axis((1, 20, 0, 600))
    plt.xlabel("N")
    plt.ylabel("average score of top N candidates")
    plt.title("Retrieval Performance vs N", fontsize=40)

plt.show()

#TODO: required figures
# At least one example of a final Smith-Waterman alignment for a retrieved protein