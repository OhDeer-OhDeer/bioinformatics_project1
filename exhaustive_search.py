import smith_waterman
from timeit import default_timer as timer
import pickle
from Bio import SeqIO


# Run full smith-waterman search on all database sequences
def single_query(query, db, show_alignment):
    start = timer()

    aln_list = []
    for s in db:
        # Append        optimal alignment    of the query   against sequence s
        aln_list.append(smith_waterman.align(query, s))
    aln_list.sort(key = lambda x: x.score, reverse=True)

    if show_alignment:
        a = aln_list[0]
        print("\nalignment of " + a.seq1[1:] + " and " + a.seq2[1:])
        smith_waterman.print_alignment(a)
 
    end = timer()
    print("time is " + str(end - start))

    return end - start, aln_list


# Compute exhaustive results. Should only have to run this once.
if __name__ == "__main__":
    # queries from database
    queries = []
    for record in SeqIO.parse("CS3824_P1_queries.fasta", "fasta"):
        queries.append(str(record.seq))

    # the two provided databases
    db1000 = []
    for record in SeqIO.parse("CS3824_P1_database_1000.fasta", "fasta"):
        db1000.append(str(record.seq))

    db5000 = []
    for record in SeqIO.parse("CS3824_P1_database_5000.fasta", "fasta"):
        db5000.append(str(record.seq))

    print("Running exhaustive search")
    exhaust_runtimes_1000 = []
    exhaust_runtimes_5000 = []
    exhaust_aln_lists_1000 = []
    exhaust_aln_lists_5000 = []

    """
    for query in queries:
        time1000, seq_list_1000 = single_query(query, db1000, True)
        exhaust_runtimes_1000.append(time1000)
        exhaust_aln_lists_1000.append(seq_list_1000)
    # Store exhaustive results so we only have to compute them once
    pickle.dump(exhaust_runtimes_1000, open("exhaust_runtimes_1000.pkl", "wb"))
    pickle.dump(exhaust_aln_lists_1000, open("exhaust_aln_lists_1000.pkl", "wb"))
    """

    for query in queries:
        time5000, seq_list_5000 = single_query(query, db5000, True)
        exhaust_runtimes_5000.append(time5000)
        exhaust_aln_lists_5000.append(seq_list_5000)
    # Store exhaustive results so we only have to compute them once
    pickle.dump(exhaust_runtimes_5000, open("exhaust_runtimes_5000.pkl", "wb"))
    pickle.dump(exhaust_aln_lists_5000, open("exhaust_aln_lists_5000.pkl", "wb"))
