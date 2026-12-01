import smith_waterman
from timeit import default_timer as timer


# Run full smith-waterman search on all database sequences
def run(query, db, show_alignment):
    start = timer()

    aln_list = []
    for s in db:
        # Append        optimal alignment    of the query   against sequence s
        aln_list.append(smith_waterman.align(query, s))
    aln_list.sort(key = lambda x: x.score, reverse=True)

    if(show_alignment):
        a = aln_list[0]
        print("\nalignment of " + a.seq1[1:] + " and " + a.seq2[1:])
        smith_waterman.print_alignment(a)
 
    end = timer()
    print("time is " + str(end - start))

    return end - start, aln_list