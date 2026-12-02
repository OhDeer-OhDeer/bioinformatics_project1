import smith_waterman
import kmer
from timeit import default_timer as timer

# Retrieve candidates with k-mers and run smith waterman on top N candidates
# Returns running time and the number of database seq's that shared at least one
# k-mer with the query sequence
def run(k, N, query, db):

    start = timer()

    index = kmer.build_kmer_index(db, k)

    candidate_ids, num_candidates = kmer.retrieve_candidates(query, index, k, N)

    aln_list = []
    for s in candidate_ids:
        aln_list.append(smith_waterman.align(query, s))
    
    aln_list.sort(key = lambda x: x.score, reverse=True)

    total_score = 0

    for a in aln_list:
        #print("\nalignment of " + a.seq1[1:] + " and " + a.seq2[1:])
        #smith_waterman.print_alignment(a)
        total_score += a.score

    end = timer()
    #print("time is " + str(end - start))

    return end - start, num_candidates, total_score/N, aln_list
