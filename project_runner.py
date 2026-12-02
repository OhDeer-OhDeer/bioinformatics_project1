# where we perform the experiments and make plots
import exhaustive_search
import accelerated_search
import matplotlib.pyplot as plt
import pickle
import smith_waterman
from Bio import SeqIO # install biopython with pip install biopython

plt.rcParams.update({'font.size': 30})

# mini example
mini_query = "HEAGAWGHEE"
mini_db = ["PAWHEAE", "HEAGAWGHEE", "HEAGAWGHDE", "LLLVLLLAAA", "HEAGTWGHEE"]

# queries from database
queries = []
for record in SeqIO.parse("CS3824_P1_queries.fasta", "fasta"):
    queries.append(str(record.seq))
NUM_QUERIES = len(queries)

# the two provided databases
db1000 = []
for record in SeqIO.parse("CS3824_P1_database_1000.fasta", "fasta"):
    db1000.append(str(record.seq))

db5000 = []
for record in SeqIO.parse("CS3824_P1_database_5000.fasta", "fasta"):
    db5000.append(str(record.seq))

# Load exhaustive results in form of alignments ranked by score for each query
exhaust_runtimes_1000 = pickle.load(open("exhaust_runtimes_1000.pkl", "rb"))
exhaust_runtimes_5000 = pickle.load(open("exhaust_runtimes_5000.pkl", "rb"))
exhaust_aln_lists_1000 = pickle.load(open("exhaust_aln_lists_1000.pkl", "rb"))
exhaust_aln_lists_5000 = pickle.load(open("exhaust_aln_lists_5000.pkl", "rb"))

plt.rcParams.update({'font.size': 30})

#TODO: run on both databases
databases = [db1000, db5000]
ex_runtimes = [exhaust_runtimes_1000, exhaust_runtimes_5000]
ex_aln_lists = [exhaust_aln_lists_1000, exhaust_aln_lists_5000]
for db_index in range(0, len(databases)):
    db = databases[db_index]
    runtimes = []
    cnd_counts = []
    scores = []
    # Tuples of overlap between top 1/5/10 seqs of accel. and exhaustive search
    # overlaps[i] returns list of such tuples for queries[i]
    overlap_percents_1 = []
    overlap_percents_5 = []
    overlap_percents_10 = []

    print("")
    print("Running accelerated search on k = 2, 3, 4, 5")
    k_vals = [2, 3, 4, 5]
    for k in k_vals:
        print("\nk=" + str(k))
        # calculate averages across four queries
        total_runtime = 0
        total_cnd_count = 0
        total_score = 0
        overlaps_1 = 0
        overlaps_5 = 0
        overlaps_10 = 0
        for i in range(0, len(queries)):
            query = queries[i]
            # set N, subject to change
            runtime, candidates, aln_list = accelerated_search.run(k, 11, query, db)
            score = 0 # TODO: UPDATE NOT TO USE SCORE
            total_runtime += runtime
            total_cnd_count += candidates
            total_score += score

            # Count overlap between top scores. Doesn't distinguish between
            # different alignments with identical scores.
                                    # top 1
            if aln_list[0] == ex_aln_lists[db_index][i][0]:
                overlaps_1 += 1
            for a in range(0, 5):   # top 5
                if aln_list[a] in ex_aln_lists[db_index][i][:5]:
                    overlaps_5 += 1
            for a in range(0, 10):  # top 10
                if aln_list[a] in ex_aln_lists[db_index][i][:10]:
                    overlaps_10 += 1

            # for debugging
            """
            print("Exhaustive Top 1-10:")
            for j in range(0, 10):
                smith_waterman.print_alignment(exhaust_aln_lists_1000[i][j])
            print("Accelerated Top 1-10:")
            for j in range(0, 10):
                smith_waterman.print_alignment(aln_list[j])
            """

        runtimes.append(total_runtime / NUM_QUERIES)
        cnd_counts.append(total_cnd_count / NUM_QUERIES)
        scores.append(total_score / NUM_QUERIES)
        overlap_percents_1.append(overlaps_1 / (NUM_QUERIES * 0.01))
        overlap_percents_5.append(overlaps_5 / (NUM_QUERIES * 0.01 * 5))
        overlap_percents_10.append(overlaps_10 / (NUM_QUERIES * 0.01 * 10))


    # Plot k vs runtime
    plt.subplot(221)
    plt.plot(k_vals, runtimes, linewidth=4)
    plt.axis((2, 5, 0, 2.5))
    plt.xlabel("k")
    plt.ylabel("runtime (seconds)")
    plt.title("Runtime vs k", fontsize=40)
    # Plot k vs number of candidate sequences
    plt.subplot(222)
    plt.plot(k_vals, cnd_counts, linewidth=4)
    plt.axis((2, 5, 0, 6000))
    plt.xlabel("k")
    plt.ylabel("number of candidates")
    plt.title("Number of Candidate Sequences vs k", fontsize=40)
    # Plot k vs retrieval performance as measured by overlap with exhaustive
    plt.subplot(223)
    # first query; three lines for top 3, 5, and 10 overlap
    plt.plot(k_vals, overlap_percents_1, label="Top 1", linewidth=10)
    plt.plot(k_vals, overlap_percents_5, label="Top 5", linewidth=4)
    plt.plot(k_vals, overlap_percents_10, label="Top 10", linewidth=4)
    plt.xlabel("k")
    plt.ylabel("% overlap with exhaustive search")
    plt.legend()

    # Returns scores as good as 4 or 5
    opt_k = 3

    print("")
    print("Accelerated search with varying N")

    #TODO: run on both databases
    scores = []
    # N must be at least 10 for overlap measurement but higher values are slower
    N_vals = range(10, 15)
    for N in N_vals:
        print("\nN=" + str(N))
        # calculate averages across four queries
        total_runtime = 0
        total_cnd_count = 0
        total_score = 0
        for query in queries:
            # set N, subject to change
            run_metrics = accelerated_search.run(opt_k, N, query, db)
            total_score += run_metrics[2] # Just extract score information
        scores.append(total_score / 4)

    # TODO: USE OVERLAP RATHER THAN SCORE
    # Plot candidate set-size N vs retrieval performance
    plt.subplot(224)
    plt.plot(N_vals, scores, linewidth=4)
    plt.axis((1, 20, 0, 600))
    plt.xlabel("N")
    plt.ylabel("average score of top N candidates")
    plt.title("Retrieval Performance vs N", fontsize=40)

plt.show()

#TODO: required figures
# At least one example of a final Smith-Waterman alignment for a retrieved protein