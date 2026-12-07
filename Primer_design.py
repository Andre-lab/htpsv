
# Mutagenesis primer generator

# What this script does:
#   For one or more amino acid positions in your gene, it designs
#   primers that swap the original amino acid for a new one.
#   It uses a primer template with "NNN" as a placeholder for the
#   codon, and replaces NNN with the codon of the desired amino acid.
#   The results are written to a FASTA file and printed on screen.



# 1) GENETIC CODE
# Dictionary: amino acid (one-letter code) -> all codons that encode it.
# Example: 'M' (methionine) has only one codon, ATG.

genetic_code = {
    'A': ['GCT', 'GCC', 'GCA', 'GCG'],
    'R': ['CGT', 'CGC', 'CGA', 'CGG', 'AGA', 'AGG'],
    'N': ['AAT', 'AAC'],
    'D': ['GAT', 'GAC'],
    'C': ['TGT', 'TGC'],
    'Q': ['CAA', 'CAG'],
    'E': ['GAA', 'GAG'],
    'G': ['GGT', 'GGC', 'GGA', 'GGG'],
    'H': ['CAT', 'CAC'],
    'I': ['ATT', 'ATC', 'ATA'],
    'L': ['TTA', 'TTG', 'CTT', 'CTC', 'CTA', 'CTG'],
    'K': ['AAA', 'AAG'],
    'M': ['ATG'],
    'F': ['TTT', 'TTC'],
    'P': ['CCT', 'CCC', 'CCA', 'CCG'],
    'S': ['TCT', 'TCC', 'TCA', 'TCG', 'AGT', 'AGC'],
    'T': ['ACT', 'ACC', 'ACA', 'ACG'],
    'W': ['TGG'],
    'Y': ['TAT', 'TAC'],
    'V': ['GTT', 'GTC', 'GTA', 'GTG']
}

# Inverted lookup: codon -> amino acid (e.g. 'GCT' -> 'A').
# Used later to find out which amino acid is currently at a position.
codon_to_aa = {codon: aa for aa, codons in genetic_code.items() for codon in codons}



# 2) HELPER FUNCTIONS


def reverse_complement(seq):
    """
    Returns the reverse complement of a DNA sequence.
    Needed for reverse primers, which bind to the opposite strand.
    Example: 'ATGC' -> 'GCAT'
    Note: only works for UPPERCASE letters (A, T, C, G).
    """
    comp = str.maketrans("ATCG", "TAGC")  # A<->T, C<->G
    return seq.translate(comp)[::-1]       # swap bases, then reverse the order


def hamming_distance(c1, c2):
    """
    Counts at how many positions two codons differ.
    Example: 'GCT' vs 'GCC' -> 1 difference (last base).
    """
    return sum(a != b for a, b in zip(c1, c2))


def get_best_codon(wt_codon, target_aa):
    """
    Many amino acids have several codons. This picks the codon for the
    new amino acid that is MOST SIMILAR to the original (wild-type) codon,
    so that as few bases as possible need to change in the primer.
    """
    candidates = genetic_code[target_aa]  # all codons for the new amino acid
    best = min(candidates, key=lambda c: hamming_distance(wt_codon, c))
    return best



# 3) MAIN FUNCTION: builds the primers


def generate_primers(
    template,           # primer sequence containing "NNN" where the new codon goes
    full_sequence,      # complete coding sequence (CDS) of your gene, starting with ATG
    codon_indices,      # list of amino acid positions to mutate, e.g. [9, 15]
    aa_mutations,       # list of amino acids to introduce, e.g. ['A', 'C', 'D']
    direction="forward",  # "forward" or "reverse" primer
    output_file=" "       # name/path of the output file, e.g. "primers.fasta"
):
    primers = []  # collects (name, primer sequence) pairs

    # Loop over every position that should be mutated
    for idx_i, codon_index in enumerate(codon_indices):

        # Cut the wild-type codon out of the gene.
        # Position 1 = first codon = bases 0-2 in Python (counting starts at 0),
        # hence (codon_index - 1) * 3.
        wt_codon = full_sequence[(codon_index - 1)*3 : codon_index*3]

        # Look up which amino acid this codon encodes ("X" if unknown)
        wt_aa = codon_to_aa.get(wt_codon, "X")

        # Loop over every amino acid we want to introduce at this position
        for mut_aa in aa_mutations:

            # Skip if the new amino acid is the same as the original
            if mut_aa == wt_aa:
                continue

            # Choose the codon with the fewest changes compared to wild type
            best_codon = get_best_codon(wt_codon, mut_aa)

            # For a reverse primer the codon must be reverse-complemented,
            # because the primer binds to the opposite strand
            insert = best_codon
            if direction == "reverse":
                insert = reverse_complement(best_codon)

            # Put the new codon into the template instead of "NNN"
            # (the "1" means: replace only the first NNN found)
            primer = template.replace("NNN", insert, 1)

            # Name the mutant in standard notation: original AA + position + new AA
            # Example: M1A = methionine at position 1 changed to alanine
            name = f"{wt_aa}{codon_index}{mut_aa}"
            primers.append((name, primer))

    # Write all primers to a FASTA file:
    # a line starting with ">" is the name, the next line is the sequence
    with open(output_file, "w") as f:
        for name, seq in primers:
            f.write(f">{name}\n{seq}\n")

    return primers



# 4) YOUR INPUT: edit this part


# Coding sequence of your gene (from the start codon ATG onwards)
full_sequence = "ATGGCCATcctcagtcgatcgatccgacgtatagctagctatgcacgtctgagctatgctagctagct"

# Primer template (e.g. from GoldenMutagenesis): "NNN" marks the codon to be replaced
template = "cctcagtcgatcgatcNNNcgtatagctagctatgc"

# Which amino acid positions to mutate (1 = first codon of the gene)
codon_indices = [1]

# Which amino acids should be introduced at these positions
aa_mutations = ['A', 'C', 'D']

# Run the function and save the result to primers.fasta
primers = generate_primers(
    template,
    full_sequence,
    codon_indices,
    aa_mutations,
    direction="forward",
    output_file="primers.fasta"
)

# Also print every primer in the terminal as (name, sequence)
for p in primers:
    print(p)