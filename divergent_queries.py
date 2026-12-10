import random
import matplotlib.pyplot as plt
from Bio import SeqIO


# config 
DB_FILE = "CS3824_P1_database_1000.fasta"
DIVERGENCES = [0.1, 0.3, 0.5, 0.7]   # fraction of residues substituted
NUM_SOURCES = 5
INDEL_FRAC = 0.02                          # add ~2% random insertions/deletions            
SEED = 1

amino_acids = "ACDEFGHIKLMNPQRSTVWY"

# substitute amino acids and ass random indels to sequence
def mutate(seq, sub_frac, indel_frac, rng):
    
    s = list(seq)
    for pos in rng.sample(range(len(s)), round(sub_frac * len(s))):
        s[pos] = rng.choice([a for a in amino_acids if a != s[pos]])
    if indel_frac > 0:
        out = []
        for ch in s:
            r = rng.random()
            if r < indel_frac / 2:
                continue                         # deletion
            out.append(ch)
            if indel_frac / 2 <= r < indel_frac:
                out.append(rng.choice(amino_acids))       # insertion after this residue
        s = out
    return "".join(s)


def make_mutants(db, num_sources, divergences, indel_frac, seed, max_len=None):
    rng = random.Random(seed)
    eligible = [i for i, s in enumerate(db) if max_len is None or len(s) <= max_len]
    sources = rng.sample(eligible, num_sources)
    mutants = []
    for si in sources:                           # same sources at every level (paired design)
        for d in divergences:
            mutants.append({"id": f"src{si}_div{round(d * 100)}", "source_index": si,
                            "divergence": d, "seq": mutate(db[si], d, indel_frac, rng)})
    return mutants

def write_fasta(mutants, path):
    with open(path, "a") as f:
        for m in mutants:
            f.write(f">{m['id']}\n{m['seq']}\n")

if __name__ == "__main__":
    db = [str(r.seq) for r in SeqIO.parse(DB_FILE, "fasta")]
    mutants = make_mutants(db, NUM_SOURCES, DIVERGENCES, INDEL_FRAC, SEED, None)
    #write_fasta(mutants, "CS3824_P1_queries.fasta")
    write_fasta(mutants, "test.fasta")
    print(f"{len(mutants)} mutant queries written")
