# Fifty-five maximal septic chambers with primitive patchwork representatives

The manuscript [sept55.tex](sept55.tex) proves that 55 projective rigid-isotopy
chambers contain regular primitive maximal real plane septic patchworks.

## Replay the certificate

Use Python 3.11 or later, with assertions enabled, from the repository root.

```sh
python sept55.py
```

The replay uses the standard library. It checks the hashes, the census and
reductions, the arithmetic and face data used in the connections, the
lower-bound computations, and the final partition into 55 groups. The
geometric proofs in the manuscript justify the
connections and separations used by the replay.

| Files | Contents |
| --- | --- |
| [cess55_atlas.json](cess55_atlas.json) | Final partition and the 55 representative equations |
| [local_reductions.json](local_reductions.json) | Certificates for the reduction to the essential census |
| [input/](input/) | Census connections, excursions and exact witness data |
| [stage1_20261207e/out/](stage1_20261207e/out/) | Extended census |

The atlas lists coefficients in `monomials_XYZ` order. Each entry in
`coefficients_hex` is a signed hexadecimal integer. The atlas IDs are
one-based and `orbit_to_id` is indexed by zero-based census orbit number.

The earlier lower-bound archives are preserved for their internal
checksums and replays. The scripts and data named in the manuscript are
also available as individual files.

## Build the manuscript

Run `tectonic sept55.tex` or compile `sept55.tex` twice with pdfLaTeX.
The referenced figures are included.
