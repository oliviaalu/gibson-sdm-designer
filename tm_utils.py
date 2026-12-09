def wallace(seq):
    seq = seq.upper()
    count = 0
    for i in range(len(seq)):
        if seq[i] == "A" or seq[i] == "T":
            count = count+2
        elif seq[i] == "G" or seq[i] == "C":
            count = count+4
        else:
            raise ValueError(f"{seq[i]} at {i} isnt a valid base")
    return count