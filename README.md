# MinHash Genome Distance

> Two bacterial genomes are ten million k-mers. Mash compares them using a thousand numbers and gets the answer to three decimal places.

## Demo Output

![Demo](figures/demo.png)

Produced from simulated genomes by `demo.py`: sketch-estimated Mash distance against the distance computed from the complete k-mer sets, how the error shrinks with sketch size, and a distance matrix for three simulated species with two strains each.

## Why This Exists

Comparing genomes by shared k-mers is exact and completely impractical at scale: every pairwise comparison means intersecting two enormous sets. MinHash fixes it with one observation — if you hash every k-mer and keep only the s smallest values, the fraction those sketches share is an unbiased estimate of the full sets' Jaccard index. One cheap conversion turns that into an evolutionary distance. This repo builds the sketch, the estimator and the conversion in about 80 lines, then measures how wrong they are.

## How It Works

| Function | What it does |
|----------|--------------|
| `kmer_codes` | Packs every k-mer into a 64-bit integer, two bits per base |
| `splitmix64` | A fixed 64-bit mixer. Python's `hash()` is salted per process, so sketches from different runs would not compare |
| `sketch` | Keeps the s smallest distinct hashes — the bottom-s sketch |
| `jaccard` | Takes the s smallest values of the union of two sketches and asks what fraction are in both |
| `mash_distance` | A k-mer survives a substitution rate d with probability (1-d)^k, so j ≈ (1-d)^k / (2 - (1-d)^k). Inverting gives d |
| `exact_jaccard` | Ground truth from the full k-mer sets, affordable only because the demo's genomes are small |

## Results

100 kb genomes, k = 21, 5 replicates per divergence level. Mean absolute error in Mash distance:

| Sketch size | d = 0.001 | d = 0.01 | d = 0.05 | d = 0.10 |
|-------------|-----------|----------|----------|----------|
| 100    | 0.00044 | 0.00174 | 0.00645 | 0.02611 |
| 500    | 0.00017 | 0.00042 | 0.00319 | 0.00456 |
| 1,000  | 0.00010 | 0.00043 | 0.00160 | 0.00365 |
| 5,000  | 0.00008 | 0.00011 | 0.00063 | 0.00313 |
| 20,000 | 0.00003 | 0.00004 | 0.00030 | 0.00186 |

A 1,000-value sketch is 8,000 bytes against 799,840 for the full set of 99,980 distinct k-mer hashes — 100x smaller — and still puts a 1% divergence at 0.01015 against the full-set answer of 0.01019.

Error falls close to 1/√s: a 200-fold larger sketch cut the mean error 15.6-fold, and √200 is 14.1. The three-species panel comes out exactly as simulated — 0.010 within species (truth 0.01), 0.078 to 0.098 between (truth 0.08 plus strain divergence).

Note the small bias in the *exact* column: at a simulated 10% divergence, the full k-mer sets give 0.1058, not 0.100. That is not sampling error — the sketch is not involved. It is the model: the Mash formula assumes substitutions hit distinct k-mers independently, and at high divergence they do not.

## When NOT to Use This

- **Distant genomes.** Above roughly 10% divergence, few 21-mers survive, the Jaccard index collapses towards zero and the estimate becomes noise. Drop k, or use alignment.
- **Very different genome sizes.** Jaccard punishes size differences. For "is this small genome contained in that big one", use the containment index (Mash Screen) instead.
- **Low-coverage reads.** Sequencing errors create k-mers that exist in no genome. Count k-mers first and discard singletons, or Mash will report every sample as distant from every other.
- **Fine phylogenetics.** A distance matrix is not a tree. Use it to pick candidates, then align them properly.

## The Uncomfortable Truth

Two sources of error are at work here and only one of them gets smaller when you raise the sketch size. Sketching error is sampling: it falls as 1/√s, and 1,000 values is usually enough. Model error is the (1-d)^k independence assumption, and it is 6% at 10% divergence no matter how large the sketch. People tune `-s` and quietly inherit the second one.

## Further Reading

- Broder A. Z. "On the resemblance and containment of documents." Proceedings of the Compression and Complexity of Sequences (1997).
- Ondov B. D. et al. "Mash: fast genome and metagenome distance estimation using MinHash." Genome Biology (2016).
- Ondov B. D. et al. "Mash Screen: high-throughput sequence containment estimation for genome discovery." Genome Biology (2019).
- Baker D. N. & Langmead B. "Dashing: fast and accurate genomic distances with HyperLogLog." Genome Biology (2019).
