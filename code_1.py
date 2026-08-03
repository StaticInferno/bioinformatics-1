# =============================================================================
# IMPORTS
# =============================================================================
import math
import copy
import random

# =============================================================================
# FUNCTIONS
# =============================================================================

def pattern_count(text:str, pattern:str):
    """Counts the number of times a `pattern` appears in `text`. 

    Args:
        text (str): long nucleotide string, 
        pattern (str): short nucleotide string

    Returns:
        count (int): number of times pattern appears in `text`
    """    
    k = len(pattern)
    count = 0
    # For every nucleotide (except the last k-1 number of nts)
    for i in range(0, (len(text) - (k-1))):
        frame = text[i:i+k]
        if frame == pattern:
            count += 1
    return count

def frequency_map(text:str, k:int):
    """Finds every kmer in `text` and counts how often they occur. 

    Args:
        text (str): long nucleotide string, 
        k (int): size of kmer

    Returns:
        freq_map (dict): {every kmer (str): how often it occurs in `text` 
            (int)}
    """    
    freq_map = {} # Dict of kmer: count
    n = len(text) # Length of text
    for i in range(0, n - (k-1)): # For every frame
        pattern = text[i:i+k]
        if pattern in freq_map:
            freq_map[pattern] += 1
        else:
            freq_map[pattern] = 1
    return freq_map

def frequent_words(text:str, k:int):
    """ Returns kmers that appear most often in `text`.
    Depends on `frequency_map` func. 
    
    Args:
        text (str): nucleotide string
        k (int): size of kmer
    
    Returns:
        freq_patterns (list): kmers found most common in `text`
    """
    freq_patterns = [] # List of frequent kmers (str) to be returned
    freq_map = frequency_map(text, k) # Frequency of every kmer (dict)
    freq_vals = list(freq_map.values()) # Put values in a list
    max_val = max(freq_vals) # Get the max value
    for kmer in freq_map:
        kmer_freq = freq_map[kmer]
        if kmer_freq == max_val:
            freq_patterns.append(kmer)
    return freq_patterns

def reverse_complement(text:str):
    """ Reverse complements DNA
    
    Args:
        text (str): sequence to reverse complement

    Returns:
        rev_complement (str): reverse complement of `text`
    """
    # Reverse
    reverse = ""
    for i in text:
        reverse = i + reverse
    # Complement
    rev_complement = ""
    for i in reverse:
        if i == "A":
            rev_complement += "T"
        elif i == "T":
            rev_complement += "A"
        elif i == "C":
            rev_complement += "G"
        elif i == "G":
            rev_complement += "C"
    return rev_complement

def pattern_matching(text:str, pattern:str):
    """ Outputs starting positions as a list 
    where pattern appears in text. 

    Args:
        text (str): nucleotide string
        pattern (str): pattern to look for
    
    Returns:
        positions (list): starting positions (int) 
        where pattern appears in text
    """
    n = len(text)
    k = len(pattern)
    positions = []
    for i in range(0, n - (k-1)):
        kmer = text[i:i+k]
        if pattern == kmer:
            positions.append(i)
    return positions

def find_clumps(text:str, k:int, l:int, t:int):
    """ Finds clumps of a particular pattern in a text within a given
    length in the text. Depends on `frequency_map` function
    
    Args:
        text (str): genome
        k (int): kmer length
        l (int): length within genome to search
        t (int): number of times the kmer should appear
    
    Returns:
        patterns (list): list of patterns (str)
    """
    patterns = [] # Empty array of strings
    n = len(text)

    for i in range(0, n - (l-1)):
        print(f"Window {i}/{n-(l-1)}")
        window = text[i:i+l] # Define the window in the genome.
        freq_map = frequency_map(window, k) # Get a freq map of the window
        for key in freq_map:
            if freq_map[key] >= t: # Look for entries greater than t
                patterns.append(key) # Append that pattern to the list
    patterns = list(set(patterns)) # Remove duplicates
    return patterns

def skew(text:str):
    """Gives values of each letter in text as a list
    
    Args:
        text (str): nucleotide sequence
    
    Returns:
        skew (list): list of values (int) assigned to each nucleotide
    """
    skew = [0]
    for i in range(len(text)):
        # Get the prev number
        prev_val = skew[i]
        nucl = text[i]
        if nucl == "A" or nucl == "T":
            skew.append(prev_val)
        # If C, -1
        elif nucl == "C":
            val = prev_val - 1
            skew.append(val)
        # If G, +1
        elif nucl == "G":
            val = prev_val + 1
            skew.append(val)
    return skew

def min_skew(text:str):
    """Finds all points where skew hits a minimum. 
    Depends on `skew` function.
    
    Args:
        text (str): nucleotide sequence
    
    Returns:
        min_positions (list): list of points (int)
        where skew hits a minimum
    """
    skew_map = skew(text)
    min_score = min(skew_map)
    min_positions = []
    # In a skew map, the first 0 doesn't count.
    # The positions on the skew map indicates position on genome, 
    # starting from 1
    for i in range(0, len(skew_map)):
        if skew_map[i] == min_score:
            min_positions.append(i)
    return min_positions

def hamming_distance(p:str, q:str):
    """Counts the mismatches between 2 equal strings p and q 
    AKA the Hamming distance.

    Args:
        p (str): one string
        q (str): another string
    
    Returns:
        count (int): number of mismatches between `p` and `q`
    """
    if len(p) != len(q):
        return
    count = 0
    for i in range(0, len(p)):
        if p[i] != q[i]:
            count += 1
    return count

def approx_pattern_match_pos(pattern:str, text:str, d:int):
    """Finds all approximate occurences of a pattern in a string. 
    Depends on `hamming_distance` function.

    Args:
        pattern (str): pattern to search for
        text (str): nucleotide sequence
        d (int): hamming distance (allowable mismatches)
    
    Returns:
        positions (list): pattern start positions (int) (0 indexed)
    """
    k = len(pattern)
    n = len(text)
    positions = []
    for i in range(0, n - (k-1)):
        frame = text[i:i+k]
        # Hamming distance between pattern and frame
        ham_dist = hamming_distance(pattern, frame)
        # Add starting position to list if hamming distance is in range
        if ham_dist <= d:
            positions.append(i)
    return positions

def approx_pattern_match_count(pattern:str, text:str, d:int):
    """Takes `approx_pattern_match_pos` function and counts the positions.

    Args:
        pattern (str): pattern to search for
        text (str): nucleotide sequence
        d (int): hamming distance (allowable mismatches)

    Returns:
        count (int): number of positions generated from the
        `approx_pattern_match_pos` function
    """
    positions = approx_pattern_match_pos(pattern, text, d)
    count = len(positions)
    return count

def immediate_neighbours(pattern:str):
    """Finds the immediate neighbours of a pattern
    
    Args:
        pattern (str): pattern
    
    Returns:
        neighbourhood (list): immediate neighbours (str) of `pattern`
    """
    neighbourhood = [pattern]
    k = len(pattern)
    nucleotides = ["A", "C", "G", "T"]

    for i in range(len(pattern)):
        symbol = pattern[i]
        print(f"Symbol: {symbol} at position {i}")
        for nucleotide in nucleotides:
            if symbol != nucleotide:
                #pattern but pattern[i] is replaced by nucleotide.
                neighbour = pattern.replace(pattern[i], nucleotide)
                neighbourhood.append(neighbour)
    return neighbourhood

def neighbours(pattern:str, d:int):
    """Finds the neighbours of a text with hamming distance `d`. 
    Depends on `hamming_distance` function. 
    `suffix` = remove the first symbol of the `pattern`. 
    To generate `neighbours(CAA, 1)`, first form `neighbours(AA, 1)`. 
    This results in `[AA, CA, GA, TA, AC, AG, AT]`.
    You want to also generate `neighbours(AA, 1)`, 
    `neighbours(CA, 1)` etc. for all entries in the list. 
    Eventually you will have to generate `neighbours(A, 1)` or 
    `neighbours(C, 1)` which will just return `[A, C, G, T]`. 
    If these results, compared to the original `suffix` has a 
    lower hamming distance than `d`, you can put any nucleotide in 
    front of this `suffix`. If it is equal to `d`, just add the first 
    character back on.

    Args:
        pattern (str): pattern you want to find the neighbours of
        d (int): hamming distance
    
    Returns:
        neighbourhood (list): neighbours (str) of `pattern` with 
        hamming distance of `d`
    """
    # If Hamming distance is 0, return the input.
    if d == 0:
        return [pattern]
    # If the pattern is 1 nucleotide, there's no suffix. 
    # Return A, C, G, T.
    if len(pattern) == 1:
        return ["A", "C", "G", "T"]
    
    # Initialise the output as an empty set
    neighbourhood = []

    # Suffix is the pattern minus the first character
    suffix = pattern[1:]
    first_char = pattern[0]
    
    # Generate the neighbourhood of the suffix iteratively 
    # until only the 4 nucleotides remain.
    suffix_nbs = neighbours(suffix, d)
    for text in suffix_nbs:
        # If the hamming distance between this neighbour and the 
        # suffix is less than d, you can add any nucleotide in 
        # front of the suffix's neighbours and add it to the 
        # neighbourhood
        if hamming_distance(suffix, text) < d:
            for n in ["A", "C", "G", "T"]:
                neighbour = n + text
                neighbourhood.append(neighbour)
        # If not then add the first character of the pattern back 
        # onto this neighbour of the suffix
        else:
            neighbour = first_char + text
            neighbourhood.append(neighbour)
    return neighbourhood

def iterative_neighbours(pattern:str, d:int):
    """ Does the same thing as `recursive_neighbours` function but iterative. 
    Depends on `immediate_neighbours` function. 
    """
    # Start with just the pattern in a list
    neighbourhood = [pattern]
    # Do the following process d number of times
    for i in range(1, d):
        for text in neighbourhood:
            # Get the immediate neighbours of every entry
            immed_nbs = immediate_neighbours(text)
            # Add them to the neighbourhood list
            neighbourhood.append(immed_nbs)
            # Remove duplicates
            neighbourhood = set(neighbourhood)
    return neighbourhood

def frequent_words_with_mismatches(text:str, k:int, d:int):
    """Finds frequent kmers in a text but they can have mismatches. 
    Depends on `neighbours` function. 

    Args:
        text (str): nucleotide sequence, 
        k (int): kmer size, 
        d (int): hamming distance

    Returns:
        patterns (list): frequent kmers (str) that have `d` mismatches
    """
    patterns = []
    freq_map = {}
    n = len(text)
    # For every frame in the text
    for i in range(0, n - (k-1)): # i = the start position of the frame
        # This frame of length k is recorded as a pattern
        pattern = text[i:i+k]
        print(pattern)
        # Generate the neighbourhood of this pattern
        neighbourhood = neighbours(pattern, d)
        # If the neighbour is not in the freq_map, add it and assign it 
        # frequency of 1. If it exists, add 1 to its frequency.
        for neighbour in neighbourhood:
            if neighbour not in freq_map.keys():
                freq_map[neighbour] = 1
            else:
                freq_map[neighbour] += 1
    # Find the max value in the freq_map
    freq_vals = list(freq_map.values())
    max_val = max(freq_vals)

    # If a key has the max value, add it to the patterns list to be 
    # returned
    for key in freq_map.keys():
        if freq_map[key] == max_val:
            patterns.append(key)
            
    return patterns

def freq_words_mismatch_rev_comp(text:str, k:int, d:int):
    """Finds frequent kmers in a text AND ITS REVERSE COMPLEMENT but 
    they can have mismatches. 
    Depends on `reverse_complement` and `frequent_words_with_mismatches` 
    functions.
    
    Args:
        text (str): nucleotide sequence 
        k (int): kmer size
        d (int): hamming distance

    Returns:
        patterns_normal (list): output of `frequent_words_with_mismatches`
        patterns_rev_comp (list): output of `frequent_words_with_mismatches` 
        but `text` has been reverse complemented
    """
    # Get the reverse complement sequence
    rev_comp = reverse_complement(text)
    patterns_normal = frequent_words_with_mismatches(text, k, d)
    patterns_rev_comp = frequent_words_with_mismatches(rev_comp, k, d)
    
    return patterns_normal + patterns_rev_comp

def motif_enumeration(k:int, d:int, text:list):
    """In each sequence in `text` find a `k`-mer. Each of those kmers need to be
    `d` mismatches apart from the kmer from the first sequence. Uses `hamming_
    distance` function. 
    
    Args:
        text (list): list of dna sequences
        k (int): length of kmer
        d (int): number of mismatches
    
    Returns:
        patterns (list): list of kmers from each sequence in `text`
    """
    patterns = [] # output
    
    # Define the kmers from the first sequence
    first_str_kmers = []
    for i in range(0, len(text[0]) - k + 1):
        kmer = text[0][i:i+k]
        first_str_kmers.append(kmer)
    
    # Make neighbours of first_str_kmers
    first_str_kmers_nbs = []
    for i in first_str_kmers:
        nb_kmers = neighbours(i, d)
        for nb in nb_kmers:
            first_str_kmers_nbs.append(nb)

    for kmer in first_str_kmers_nbs:
        counter = 0 # number of sequences kmer is in
        for seq in text:
            found = False # kmer not found in sequence yet
            # Scan every frame
            for i in range(0, len(seq) - k + 1):
                frame = seq[i:i+k]
                # Hamming distance between kmer and frame
                hd = hamming_distance(kmer, frame)
                if hd <= d: # Acceptable hamming distance
                    counter += 1 # Found in this sequence
                    found = True
                    break # Stop this for-loop
            if found == True:
                continue # Go to the next sequence
        # If kmer is in all sequences, add to patterns
        if counter == len(text):
            patterns.append(kmer)
    
    # Remove duplicates from patterns
    patterns = list(dict.fromkeys(patterns))
    
    return patterns

def count(motifs:list):
    """Counts the number of times a nucleotide appears in a list of sequences.

    Args:
        motifs (list): List of sequences

    Returns:
        profile_list (list)
    """    
    # profile should look like this:
    # {"A": [1, 3, 0, 4], "C": [], etc.}
    profile = {"A": [],
               "C": [],
               "G": [],
               "T": []}
    
    # Make a list of every nucleotide in a column
    for pos in range(len(motifs[0])):
        col = []
        for motif in motifs:
            col.append(motif[pos])
        # How many A, C, G, T are in that column
        for n in profile:
            n_count = col.count(n)
            profile[n].append(n_count)
    
    # Converts dict to list in order of ACGT
    profile_list = [profile[n] for n in profile]

    return profile_list

def score(motifs:list):
    """Score is a number based on how different each motif in an alignment is. 
    High score = bad. Low score = good. 

    Args:
        motifs (list): List of motifs (str)
    
    Returns:
        total_score (int): Total mismatches
    """
    total_score = 0
    profile = count(motifs)
    # For each column, find the highest number, then subtract it from the total
    for pos in range(len(profile[0])):
        col = [] # Should be arranged as ACGT
        for n in profile:
            col.append(n[pos])
        highest_n = max(col)
        mismatches = len(motifs) - highest_n
        total_score += mismatches

    return total_score

def profile(motifs:list):
    """Calculates the profile of a list of sequences.

    Args:
        motifs (list): List of sequences

    Returns:
        profile_list (list)
    """    
    # profile should look like this:
    # {"A": [0.9, 0.8, 0.2, 0, 2], "C": [], etc.}
    profile = {"A": [],
               "C": [],
               "G": [],
               "T": []}
    
    # Make a list of every nucleotide in a column
    for pos in range(len(motifs[0])):
        col = []
        for motif in motifs:
            col.append(motif[pos])
        # How many A, C, G, T are in that column
        for n in profile:
            n_count = col.count(n)
            n_decimal = n_count/len(col)
            profile[n].append(n_decimal)
    
    # Converts dict to list in order of ACGT
    profile_list = [profile[n] for n in profile]

    return profile_list

def profile_pseudo(motifs:list):
    """Calculates the profile of a list of sequences with pseudocounts.

    Args:
        motifs (list): List of sequences

    Returns:
        profile_list (list)
    """    
    # profile should look like this:
    # {"A": [0.9, 0.8, 0.2, 0, 2], "C": [], etc.}
    profile = {"A": [],
               "C": [],
               "G": [],
               "T": []}
    
    # Make a list of every nucleotide in a column
    for pos in range(len(motifs[0])):
        col = []
        for motif in motifs:
            col.append(motif[pos])
        # How many A, C, G, T are in that column
        for n in profile:
            n_count = col.count(n) + 1
            n_decimal = n_count/len(col)
            profile[n].append(n_decimal)
    
    # Converts dict to list in order of ACGT
    profile_list = [profile[n] for n in profile]

    return profile_list

def consensus(motifs:list):
    """Uses `profile` func to generate the consensus sequence from list of motifs

    Args:
        motifs (list): List of DNA motifs (str)

    Returns:
        cons_seq (str): Consensus sequence
    """
    prof = profile(motifs)
    cons_seq = ""
    # for each column in the profile, pick the one that has the highest number
    # For each column, find the nucleotide with the highest probability
    for pos in range(len(prof[0])):
        col = [n[pos] for n in prof]
        n_index = col.index(max(col))
        if n_index == 0:
            cons_seq += "A"
        elif n_index == 1:
            cons_seq += "C"
        elif n_index == 2:
            cons_seq += "G"
        elif n_index == 3:
            cons_seq += "T"
    return cons_seq

def entropy(motifs:list):
    """Calculates the entropy (dw about it) of a list of sequences. Depends
    on `profile` func

    Args:
        motifs (list): List of sequences

    Returns:
        entropy (int)
    """
    entropy = 0
    prof = profile(motifs)
    for pos in range(len(prof[0])):
        # Entropy calculation per position
        pos_entropy = 0
        for n in prof:
            p = n[pos]
            if p > 0:
                n_entropy = p * math.log2(p)
            elif p == 0: # Log2 doesn't like zeroes
                n_entropy = 0.0
            pos_entropy += n_entropy
        if pos_entropy < 0:
            pos_entropy = -pos_entropy
        entropy += pos_entropy
    return entropy

def distance_btw_pattern_strings(pattern:str, dna:list):
    """Distance between a `pattern` and the kmer with the lowest hamming
    distance in a sequence. Does this for every sequence in a list. 
    Depends on `hamming_distance()`.

    Args:
        pattern (str): Starting kmer
        dna (list): List of sequences (str)

    Returns:
        distance (int): Sum of the lowest hamming distances between
        `pattern` and a sequence in `dna`
    """
    k = len(pattern)
    distance = 0
    for seq in dna:
        # Set hamming distance to max
        lowest_hd = k
        # For each kmer, compare hamming distance
        for i in range(len(seq) - k + 1):
            kmer = seq[i:i+k]
            hd = hamming_distance(pattern, kmer)
            if lowest_hd > hd:
                lowest_hd = hd
        distance += lowest_hd
    return distance

def allstrings(k:int):
    """Makes a list of every possible sequence of length `k`.
    Depends on `neighbours` function.

    Args:
        k (int): length of kmer
    
    Returns:
        strings (list)
    """
    strings = []
    
    # Make a starting kmer
    start_kmer = "A" * k

    # Get all neighbours of hamming distance k (as far away as possible)
    strings = neighbours(start_kmer, k)
    
    return strings

def median_string(k:int, dna:list):
    """Finds a pattern that minimises the distance between strings from 
    a list of DNA strings. Depends on `allstrings` and 
    `distance_btw_pattern_strings` functions

    Args:
        k (int): length of kmer
        dna (list): list of sequences to look for kmers in

    Returns:
        _str_: kmer with the least distance between sequences in `dna`
    """
    lowest_dist = k
    patterns = allstrings(k)
    median = ""
    for i in patterns:
        dist = distance_btw_pattern_strings(i, dna)
        if lowest_dist > dist:
            lowest_dist = dist
            median = i
    return median

def prob_from_prof(pattern: str, prof: list):
    """Profile is based on how likely it is for this `pattern` to exist 
    according to the motif `prof`. High score = good. Low score = bad. 
    Multiplies the percentage chances which results in a score < 1. More 
    likely to result in a score of 0

    Args:
        pattern (str): Kmer
        prof (list): List of lists of percentages for each nucleotide 
            possibility

    Returns:
        kmer_prob (int)
    """
    kmer_prob = 1 # Multiplying by zero is bad
    # Go position by position
    for pos in range(len(pattern)):
        # Look up that nucleotide in the profile matrix at the same pos
        # And multiply with the prob (temporary)
        if pattern[pos] == "A":
            kmer_prob *= prof[0][pos]
        elif pattern[pos] == "C":
            kmer_prob *= prof[1][pos]
        elif pattern[pos] == "G":
            kmer_prob *= prof[2][pos]
        elif pattern[pos] == "T":
            kmer_prob *= prof[3][pos]
    return kmer_prob

def profile_most_probable(text:str, k:int, prof:list):
    """For every `k`-mer in `text`, find the kmer that scores the highest 
    based on a `profile`. Uses the `profile` function. 

    Args:
        text (str): Sequence to search in
        k (int): Length of kmer to look for
        prof (list): Arranged in order of ACGT, chance that that nucleotide 
            will show up in that position
    Returns:
        most_prob_kmer (str): Kmer that scores the highest in the profile
    """
    highest_prob = -1
    most_prob_kmer = ""
    
    # Cycle through every kmer
    for i in range(len(text) - k + 1):
        kmer = text[i:i+k]
        prob = prob_from_prof(kmer, prof)
        # Replace the old winner if the new kmer has a higher prob
        if prob > highest_prob:
            highest_prob = prob
            most_prob_kmer = kmer

    return most_prob_kmer

def bad_greedy_motif_search(k:int, t:int, dna:list): 
    """Finds the best possible motifs from a list of sequences `dna`. 
    Uses the `score`, `profile`, and `profile_most_probable` 
    functions. It still works just doesn't generate the "correct" answer.

    Args:
        dna (list): list of sequences to look for kmers in
        k (int): length of kmer to look for
        t (int): number of sequences in `dna` (never used)
    
    Returns:
        _list_: List of the best (lowest scoring) motifs from `dna` sequences
    """
    # Initialise motif matrix
    best_motifs = [seq[0:k] for seq in dna]
    print(f"Sequences: {dna}")
    print(f"First motifs: {best_motifs}")
    print(f"seq0: {dna[0]}")

    # Iterates through every kmer in the first sequence of the list
    for pos in range(len(dna[0])-k+1):
        # Makes a copy of the best motifs and replaces the first motif of that
        # with a new motif from the first sequence 
        seq0_kmer = dna[0][pos:pos+k]
        print(f"kmer {pos} of {dna[0]}: {seq0_kmer}")
        motifs = copy.deepcopy(best_motifs)
        motifs[0] = seq0_kmer
        print(f"temp motif list: {motifs}")

        # Make a profile of this motif list then for each sequence, picks out
        # the best motif, replaces the old one, makes a new profile, etc.
        for seq in range(1,len(dna)):
            motifs_profile = profile(motifs)
            print(f"motifs profile: {motifs_profile}")
            print(f"sequence {seq}: {dna[seq]}")
            pmp_kmer = profile_most_probable(dna[seq], k, motifs_profile)
            print(f"profile most probable kmer: {pmp_kmer}")
            motifs[seq] = pmp_kmer
            print(f"update motifs: {motifs}")
        print(f"final new motifs: {motifs}")
        print(f"score motifs: {score(motifs)}; score best motifs: {score(best_motifs)}")

        # Old best_motifs is replaced by a lower scoring list
        if score(motifs) < score(best_motifs):
            print(f"motifs ({motifs}) replaces best motifs ({best_motifs})")
            best_motifs = motifs
        else:
            print(f"best motifs ({best_motifs}) are not replaced")

    return best_motifs

def greedy_motif_search(k:int, t:int, dna:list): 
    """Finds the best possible motifs from a list of sequences `dna`. 
    Uses the `score`, `profile_pseudo`, and `profile_most_probable` functions. 
    Change `profile_pseudo` to `profile` to not use pseudocounts.

    Args:
        dna (list): list of sequences to look for kmers in
        k (int): length of kmer to look for
        t (int): number of sequences in `dna` (never used)
    
    Returns:
        _list_: Bestest (lowest scoring) list of motifs from `dna` sequences
    """
    # Initialise motif matrix
    best_motifs = [seq[0:k] for seq in dna]

    # Iterates through every kmer in the first sequence of the list
    for pos in range(len(dna[0])-k+1):
        seq0_kmer = dna[0][pos:pos+k]
        motifs = [seq0_kmer]

        # Make a profile of this motif list then for each sequence, picks out
        # the best motif, appends to list, makes a new profile, etc.
        for seq in range(1,len(dna)):
            motifs_profile = profile_pseudo(motifs)
            pmp_kmer = profile_most_probable(dna[seq], k, motifs_profile)
            motifs.append(pmp_kmer)

        # Old best_motifs is replaced by a lower scoring list
        if score(motifs) < score(best_motifs):
            best_motifs = motifs

    return best_motifs

def randomised_motif_search(k:int, t:int, dna:list, iter:int):
    """Uses RNG and lots of iterations to find the best motifs in a list of
    `dna` sequences. Runs the main RMS loop `iter` times and adds the result
    to a dict where the score is the key and the list of best motifs as the
    value. Returns the list of motifs with the lowest score. Uses `score`
    function.

    Args:
        k (int): length of kmer to look for
        t (int): number of sequences in `dna` (never used)
        dna (list): list of sequences to look for kmers in
        iter (int): number of iterations

    Returns:
        _list_: Bestest (lowest scoring) list of motifs from `dna` sequences
    """

    # Initialise reverse dictionary stores score as the key and list as the 
    # value.
    dict_best_motifs = {}

    # Runs the main RMS iter times and adds each result to dict_best_motifs
    for i in range(0,iter):
        print(f"\n======ITERATION {i}========")
        # Initialise list of random motifs from every seq in dna
        print("\nINITIALISING BEST MOTIFS")
        best_motifs = []
        for seq in dna:
            rng = random.randrange(0, len(seq)-k+1)
            best_motifs.append(seq[rng:rng+k])

        # Initialise scores to kickstart the while loop
        score_best = score(best_motifs)
        score_new = score_best + 1

        # While loop will run if the best motifs can still be optimised
        while score_new >= score_best:
            print("\nSTART LOOP")
            # Make a list of new motifs based on the profile of the best motifs
            prfl = profile_pseudo(best_motifs)
            new_motifs = [profile_most_probable(seq, k, prfl) for seq in dna]
            # Update score_new with the score of the new_motifs
            score_new = score(new_motifs)
            # If the new_motifs score is better than the previous one,
            # replace best_motifs and update the scores 
            if score_new < score_best:
                print(f"Score of new motifs: {score_new} " 
                    f"< score of old motifs: {score_best}")
                best_motifs = new_motifs
                score_best = score(best_motifs)
                print(f"score best motifs: {score_best}")
            # If the new and best scores are equal or worse, you've found
            # the best motifs. 
            else:
                print(f"best motifs maintained with score of: {score_best}")
                break
        print(f"\nEND OF LOOP")
        # Add the best motifs of this iteration to the dict. If there's a list
        # of motifs with the same score, it will be replaced.  
        dict_best_motifs[score_best] = best_motifs

    print(f"\n======END OF WHILE LOOP======")
    print(f"lowest score in dict best motifs: {min(dict_best_motifs.keys())}")

    # Return the value of the best scoring list of motifs after many iterations
    return dict_best_motifs[min(dict_best_motifs.keys())]

def gibbs_sampler(k:int, t:int, iter:int, dna:list, starts:int):
    """Finds the best possible motifs out of a list of sequences. 
    Random kmers are selected from every sequence. With each iteration `iter` 
    a random kmer is removed from the current list of motifs. This kmer is 
    replaced by the best kmer from the sequence that it came from based on 
    the profile of the current list of motifs (using `profile_most_probable` 
    function). This is done until the lowest possible score for the profile 
    of these motifs is achieved (using `profile_pseudo` and `score` 
    functions). This process is restarted `starts` times and the lowest 
    scoring set of motifs is returned. This is done is the algorithm doesn't 
    get stuck on one particular set of motifs and return a sub-optimal result. 

    Args:
        k (int): length of kmer to look for
        t (int): number of sequences in `dna`
        iter (int): number of times to iterate the sampler
        dna (list): list of dna sequences to look for kmers in
        starts (int): number of times to restart the entire sampler process

    Returns:
        _list_: Bestest (lowest scoring) list of motifs from `dna` sequences
    """
    # Initialise reverse dictionary stores score as the key and list as the 
    # value.
    dict_best_motifs = {}

    # Runs the main sampler `starts` times and adds each result to dict_best_motifs
    for i in range(0,starts):
        # Initialise list of random motifs from every seq in dna
        print("\nINITIALISING BEST MOTIFS")
        best_motifs = []
        for seq in dna:
            rng = random.randrange(0, len(seq)-k+1)
            best_motifs.append(seq[rng:rng+k])
        print(best_motifs)
        score_best = score(best_motifs)
        score_new = score_best + 1

        for i in range(iter):
            print(f"\nITERATION {i}")
            # Select random sequence to delete
            del_seq = random.randrange(0, t)
            del_seq_motifs = copy.deepcopy(best_motifs)
            del del_seq_motifs[del_seq]
            print(f"Deleting random sequence {del_seq} to get {del_seq_motifs}")

            # Generate a profile, then select the profile most probable motif from
            # the deleted sequence, then add it back in
            delseqmtf_prof = profile_pseudo(del_seq_motifs)
            replacement_motif = profile_most_probable(
                dna[del_seq], k, delseqmtf_prof)
            print(f"{replacement_motif} was profile most probable from sequence {del_seq}")
            del_seq_motifs.insert(del_seq, replacement_motif)
            new_motifs = del_seq_motifs

            score_new = score(new_motifs)
            print(f"New motifs: {new_motifs}; score: {score_new}")
            # If the new_motifs score is better than the previous one,
            # replace best_motifs and update the scores 
            if score_new < score_best:
                print(f"Score of new motifs: {score_new} " 
                    f"< score of old motifs: {score_best}")
                best_motifs = new_motifs
                score_best = score(best_motifs)
                print(f"score best motifs: {score_best}")
            # If the new and best scores are equal or worse, you've found
            # the best motifs. 
            else:
                print(f"best motifs maintained with score of: {score_best}")
        dict_best_motifs[score_best] = best_motifs
    return dict_best_motifs[min(dict_best_motifs.keys())]
    
# =============================================================================
# PROCESS
# =============================================================================
def process(func:function, input_file:str):
    """Runs your chosen `func` function using the dataset `input_file`, 
    reformats the output and puts it in `output.txt`. If you keep running it, 
    `output.txt` will get overwritten.

    Args:
        func (function): name of function
        input_file (str): name of dataset file

    Returns:
        'output.txt" (.txt file): formatted output
    """
    # Input options for each function. Add as needed
    with open(input_file, "r") as f:
        def get_line():
            return f.readline().strip()
        params = []
        # str
        if (func == reverse_complement or 
            func == skew or 
            func == min_skew or
            func == immediate_neighbours):
            text_pat = get_line()
            params = [text_pat]
        
        # str, str
        if (func == pattern_count or
            func == hamming_distance or
            func == pattern_matching):
            text_p = get_line()
            pattern_q = get_line()
            params = [text_p, pattern_q]
        
        # str, int
        if (func == frequency_map or 
            func == frequent_words or
            func == neighbours or
            func == iterative_neighbours):
            text_pat = get_line()
            k_d = int(get_line())
            params = [text_pat, k_d]

        # str, int, int, int
        if func == find_clumps:
            text = get_line()
            k, l, t = map(int, get_line().split())
            params = [text, k, l, t]

        # str, str, int
        if (func == approx_pattern_match_pos or
            func == approx_pattern_match_count):
            pattern = get_line()
            text = get_line()
            d = int(get_line())
            params = [pattern, text, d]
        
        # str, int, int
        if (func == frequent_words_with_mismatches or
            func == freq_words_mismatch_rev_comp):
            text = get_line()
            k, d = map(int, get_line().split())
            params = [text, k, d]

        # int, int, list
        if (func == motif_enumeration or
            func == greedy_motif_search):
            k, d = map(int, get_line().split())
            text = list(get_line().split())
            params = [k, d, text]

        # list
        if func == entropy:
            motifs = []
            for line in f:
                motif = str(line.strip())
                motifs.append(motif)

        # str, list
        if func == distance_btw_pattern_strings:
            pattern = get_line()
            dna = list(get_line().split())
            params = [pattern, dna]

        # int, list
        if func == median_string:
            k = int(get_line())
            dna = list(get_line().split())
            params = [k, dna]

        # str, int, list of 4 lists
        if func == profile_most_probable:
            text = get_line()
            k = int(get_line())
            profile = []
            for i in range(4):
                n_prof = list(map(float, get_line().split()))
                profile.append(n_prof)
            params = [text, k, profile]

        # int, int, list, int
        if func == randomised_motif_search:
            k, t = map(int, get_line().split())
            dna = list(get_line().split())
            iter = 1000
            params = [k, t, dna, iter]

        # int, int, int, list, int
        if func == gibbs_sampler:
            k, t, iter = map(int, get_line().split())
            dna = list(get_line().split())
            starts = 20
            params = [k, t, iter, dna, starts]

        # Perform function and clean up output
        result = func(*params)
    with open("output.txt", "w") as f:
        if type(result) == str:
            output = result

        if type(result) == int:
            output = str(result)
        
        if type(result) == list:
            # Put everything on one line separated by space
            output = " ".join(result)
        
        if type(result) == dict:
            output = ""
            # Put each entry on is own line
            for entry in result:
                output += f"{str(entry)} {str(result[entry])}\n"

        f.write(output)

# =============================================================================
# EXECUTE
# =============================================================================
# process(gibbs_sampler, "dataset_30309_11.txt")