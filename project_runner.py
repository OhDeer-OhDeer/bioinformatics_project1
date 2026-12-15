# where we perform the experiments and make plots
import accelerated_search
import kmer
import smith_waterman
import matplotlib.pyplot as plt
import pickle
from timeit import default_timer as timer
from Bio import SeqIO # install biopython with pip install biopython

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

databases = [db1000, db5000]
db_names = ["DB1000", "DB5000"]

ex_aln_lists = [exhaust_aln_lists_1000, exhaust_aln_lists_5000]

avg_exhaust_runtimes = [sum(exhaust_runtimes_1000) / len(exhaust_runtimes_1000), sum(exhaust_runtimes_5000) / len(exhaust_runtimes_5000)]

print("avg db1000 exhaustive runtime:", avg_exhaust_runtimes[0])
print("avg db5000 exhaustive runtime:", avg_exhaust_runtimes[1])
print("")

for db_index in range(0, len(databases)):
    db = databases[db_index]

    print("")
    print("Running accelerated search k vals")
    k_vals = [2, 3, 4, 5, 6, 7, 8, 9, 10]

    retrieval_runtimes = []
    cnd_counts = []
    speedup = []
    # Tuples of overlap between top 1/5/10 seqs of accel. and exhaustive search overlaps[i] returns list of such tuples for queries[i]
    overlap_percents_1 = []
    overlap_percents_5 = []
    overlap_percents_10 = []

    opt_n = 11 # set N, subject to change

    for k in k_vals:
        print("\nk=" + str(k))
        # calculate averages across four queries
        total_runtime_retrieval = 0
        total_cnd_count = 0
        
        overlaps_1 = 0
        overlaps_5 = 0
        overlaps_10 = 0

        start = timer()
        index = kmer.build_kmer_index(db, k)
        end = timer()
        index_time = end - start
        print(f"index build time for k = {k}:", index_time)

        for i in range(0, len(queries)):
            query = queries[i]

            aln_rt, retrieval_rt, candidates, aln_list = (
                accelerated_search.run(k, opt_n, query, index, False))
            total_runtime_retrieval += retrieval_rt
            total_cnd_count += candidates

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
            
            # print("Exhaustive Top 1-10:")
            # for j in range(0, 10):
            #     smith_waterman.print_alignment(ex_aln_lists[db_index][i][j])
            # print("Accelerated Top 1-10:")
            # for j in range(0, 10):
            #     smith_waterman.print_alignment(aln_list[j])
            
        total_acc_time = (total_runtime_retrieval + index_time) / NUM_QUERIES
        retrieval_runtimes.append(total_runtime_retrieval / NUM_QUERIES)
        speedup.append(avg_exhaust_runtimes[db_index] / total_acc_time)
        cnd_counts.append(total_cnd_count / NUM_QUERIES)
        overlap_percents_1.append(overlaps_1 / (NUM_QUERIES * 0.01))
        overlap_percents_5.append(overlaps_5 / (NUM_QUERIES * 0.01 * 5))
        overlap_percents_10.append(overlaps_10 / (NUM_QUERIES * 0.01 * 10))

    print("retrieval runtimes:", retrieval_runtimes)

   # Plot k vs runtime
    plt.figure()
    plt.plot(k_vals, retrieval_runtimes, '-o')
    plt.xticks(k_vals)
    plt.xlabel("k")
    plt.ylabel("Runtime (seconds)")
    plt.title(f"Runtime of Accelerated Search Retrieval vs k for {db_names[db_index]}")
    plt.savefig(f"figures/k_vs_runtime_retrieval_{db_names[db_index]}.png", dpi=300, bbox_inches="tight")

    # plot k vs speedup
    plt.figure()
    plt.plot(k_vals, speedup, '-o')
    plt.xticks(k_vals)
    plt.xlabel("k")
    plt.ylabel("Speedup")
    plt.title(f"Speedup of Accelerated Search Retrieval over Exhaustive Search for {db_names[db_index]}")
    plt.savefig(f"figures/speedup_retrieval_{db_names[db_index]}.png", dpi=300, bbox_inches="tight")
   
        
    # Plot k vs number of candidate sequences
    plt.figure()
    plt.plot(k_vals, cnd_counts, '-o')
    plt.xticks(k_vals)
    plt.xlabel("k")
    plt.ylabel("Number of Candidates")
    plt.title(f"Number of Candidate Sequences vs k for {db_names[db_index]}")
    plt.savefig(f"figures/k_vs_cands_{db_names[db_index]}_griffin.png", dpi=300, bbox_inches="tight")
    
    # Plot k vs retrieval performance as measured by overlap with exhaustive
    plt.figure()
    plt.plot(k_vals, overlap_percents_1, '-o', label="Top 1 Queries")
    plt.plot(k_vals, overlap_percents_5, marker='^', linestyle='--', label="Top 5 Queries")
    plt.plot(k_vals, overlap_percents_10, '-s', label="Top 10 Queries")
    plt.xticks(k_vals)
    plt.xlabel("k")
    plt.ylabel("% Overlap")
    plt.title(f"k vs Percent Overlap of Queries found by Accelerated \nSearch as compared with Exhaustive Search for {db_names[db_index]}")
    plt.legend()
    plt.savefig(f"figures/overlap_{db_names[db_index]}_griffin.png", dpi=300, bbox_inches="tight")

    print("")
    print("Accelerated search with varying N")

    opt_k = 4 # based on prev plots
    index_opt_k = kmer.build_kmer_index(db, opt_k)

    runtimes = []
    cnd_counts = []
   
    overlap_percents_1 = []
    overlap_percents_5 = []
    overlap_percents_10 = []

    # N must be at least 10 for overlap measurement but higher values are slower
    N_vals = [10, 20, 50, 100, 200]

    for N in N_vals:
        print("\nN=" + str(N))

        # calculate averages across four queries
        total_runtime = 0
        total_cnd_count = 0
        overlaps_1 = 0
        overlaps_5 = 0
        overlaps_10 = 0
        
        for i in range(0, len(queries)):
            query = queries[i]

            aln_rt, retrieval_rt, candidates, aln_list = accelerated_search.run(
                opt_k, N, query, index_opt_k, False)
            total_runtime += aln_rt + retrieval_rt
            total_cnd_count += candidates

            # top 1
            if aln_list[0] == ex_aln_lists[db_index][i][0]:
                overlaps_1 += 1
            for a in range(0, 5):   # top 5
                if aln_list[a] in ex_aln_lists[db_index][i][:5]:
                    overlaps_5 += 1
            for a in range(0, 10):  # top 10
                if aln_list[a] in ex_aln_lists[db_index][i][:10]:
                    overlaps_10 += 1
            
                    
        runtimes.append(total_runtime / NUM_QUERIES)
        cnd_counts.append(total_cnd_count / NUM_QUERIES)
        overlap_percents_1.append(overlaps_1 / (NUM_QUERIES * 0.01))
        overlap_percents_5.append(overlaps_5 / (NUM_QUERIES * 0.01 * 5))
        overlap_percents_10.append(overlaps_10 / (NUM_QUERIES * 0.01 * 10))


    # n vs runtime
    plt.figure()
    plt.plot(N_vals, runtimes, '-o')
    plt.xlabel("N")
    plt.ylabel("Runtime (seconds)")
    plt.title(f"Runtime of Accelerated Search vs N for {db_names[db_index]}")
    plt.savefig(f"figures/N_vs_runtime_{db_names[db_index]}_griffin.png", dpi=300, bbox_inches="tight")
    
    # Plot candidate set-size N vs retrieval performance
    plt.figure()
    plt.plot(N_vals, overlap_percents_1, '-o', label="Top 1 Queries")
    plt.plot(N_vals, overlap_percents_5, marker='^', linestyle='--', label="Top 5 Queries")
    plt.plot(N_vals, overlap_percents_10, '-s', label="Top 10 Queries")
    plt.xlabel("Candidate Set Size (N)")
    plt.ylabel("% Overlap")
    plt.title(f"N vs Percent Overlap of Queries found by Accelerated \nSearch as compared with Exhaustive Search for {db_names[db_index]}")
    plt.legend()
    plt.savefig(f"figures/overlap_vs_N_{db_names[db_index]}_griffin.png", dpi=300, bbox_inches="tight")


print("")
print(f"example alignment k = {opt_k}, N = {opt_n}, Q01, db1000\n")
index = kmer.build_kmer_index(db1000, opt_k)
accelerated_search.run(opt_k, opt_n, queries[0], index, True)