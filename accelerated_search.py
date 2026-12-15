import smith_waterman
import kmer
from timeit import default_timer as timer

# Retrieve candidates with k-mers and run smith waterman on top N candidates
# needs a kmer index passed in
def run(k, N, query, index, show_alignment):

    start = timer()
    
    candidate_ids, num_candidates = kmer.retrieve_candidates(query, index, k, N)

    retrieval_end = timer()
    #start = timer()
    
    aln_list = []
    for s in candidate_ids:
        aln_list.append(smith_waterman.align(query, s))
    
    aln_list.sort(key = lambda x: x.score, reverse=True)

    total_end = timer()

    total_score = 0
    for a in aln_list:
        total_score += a.score

    if(show_alignment):
        a = aln_list[0]
        print("\nalignment of " + a.seq1[1:] + " and " + a.seq2[1:])
        smith_waterman.print_alignment(a)


    return total_end - retrieval_end, retrieval_end - start, num_candidates, aln_list #, total_score
