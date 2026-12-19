"""MinHash sketching for genome distance, the idea behind Mash and sourmash.

Comparing two 5 Mb genomes by shared k-mers means two sets of five million
things. A bottom-s sketch keeps the s smallest hash values instead, estimates
the Jaccard index from those, and converts it to an evolutionary distance. A
1,000-value sketch is 8 kB and answers in microseconds.
"""
import numpy as np

BASE_CODE = np.full(256, 255, dtype=np.uint8)
for _i, _b in enumerate("ACGT"):
    BASE_CODE[ord(_b)] = _i

MASK64 = np.uint64(0xFFFFFFFFFFFFFFFF)


def splitmix64(x):
    """A fixed, portable 64-bit mixer. Python's own hash() is salted per process,
    so sketches built in different runs would not be comparable."""
    x = np.asarray(x, dtype=np.uint64)
    x = (x + np.uint64(0x9E3779B97F4A7C15)) & MASK64
    z = x
    z = ((z ^ (z >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)) & MASK64
    z = ((z ^ (z >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)) & MASK64
    return z ^ (z >> np.uint64(31))


def kmer_codes(seq, k):
    """Every k-mer as a 2-bit packed integer (k <= 31). Skips any k-mer
    containing a non-ACGT base."""
    codes = BASE_CODE[np.frombuffer(seq.encode(), dtype=np.uint8)]
    valid = codes != 255
    n = len(codes) - k + 1
    if n <= 0:
        return np.empty(0, dtype=np.uint64)
    packed = np.zeros(n, dtype=np.uint64)
    ok = np.ones(n, dtype=bool)
    for i in range(k):
        packed = (packed << np.uint64(2)) | codes[i:i + n].astype(np.uint64)
        ok &= valid[i:i + n]
    return packed[ok]


def sketch(seq, k=21, size=1000):
    """Bottom-s sketch: the s smallest distinct hashes of the sequence's k-mers."""
    h = np.unique(splitmix64(kmer_codes(seq, k)))
    return np.sort(h)[:size]


def jaccard(sa, sb):
    """Jaccard estimate from two bottom-s sketches.

    Merge both sketches, take the s smallest values of the union, and ask what
    fraction of those appear in both. That fraction is an unbiased estimate of
    the true Jaccard index of the full k-mer sets.
    """
    s = min(len(sa), len(sb))
    if s == 0:
        return 0.0
    union = np.unique(np.concatenate([sa, sb]))[:s]
    shared = np.intersect1d(sa, sb, assume_unique=True)
    return float(np.isin(union, shared).sum()) / s


def mash_distance(j, k=21):
    """Jaccard -> expected substitutions per site.

    If two sequences differ at rate d, a k-mer survives with probability
    (1-d)^k, so j ~ (1-d)^k / (2 - (1-d)^k). Inverting gives this.
    """
    if j <= 0:
        return 1.0
    return float(-np.log(2 * j / (1 + j)) / k)


def exact_jaccard(a, b, k=21):
    """Ground truth, by building both full k-mer sets. Only affordable because
    the demo's genomes are small."""
    sa, sb = set(kmer_codes(a, k).tolist()), set(kmer_codes(b, k).tolist())
    return len(sa & sb) / len(sa | sb)


def random_genome(rng, length):
    return "".join(rng.choice(list("ACGT"), size=length))


def mutate(rng, seq, d):
    """Substitute each base independently with probability d, always to a
    different base — so the requested rate is the realised rate."""
    arr = np.array(list(seq))
    hit = np.flatnonzero(rng.random(len(arr)) < d)
    bases = np.array(list("ACGT"))
    for i in hit:
        choices = bases[bases != arr[i]]
        arr[i] = choices[rng.integers(3)]
    return "".join(arr)
