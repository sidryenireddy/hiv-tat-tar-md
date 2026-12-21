# Structures

## Experimental

From the RCSB PDB.

| File | Entry | Method | Contents |
|---|---|---|---|
| `experimental/1ANR.pdb` | 1ANR | NMR, 20 models | HIV-1 TAR, free |
| `experimental/6CYT.pdb` | 6CYT | X-ray | TAR loop with Tat, AFF4, P-TEFb |
| `experimental/6MCE.pdb` | 6MCE | NMR, 10 models | TAR with Tat RNA-binding domain |

6CYT is the source of the Tat sequence. 1ANR is the reference for the TAR-1
comparison in Figure 5. 6MCE is the reference for the Tat binding mode.

## Predicted

AlphaFold 3 output, one directory per construct, each holding five ranked
models, confidence files, and the job request with the submitted sequence.
Full table in `constructs.csv`.

| Construct | RNA nt | Protein res | pTM | ipTM |
|---|---|---|---|---|
| `hiv-1-tat-tar-1` | 29 | 60 | 0.54 | 0.44 |
| `hiv-1-tat-tar-1-3bp` | 23 | 60 | 0.48 | 0.45 |
| `hiv-1-tat-tar-1-6bp` | 17 | 60 | 0.38 | 0.37 |
| `hiv-1-tat-tar-1-uppstemloop` | 14 | 60 | 0.54 | 0.49 |
| `hiv-1-tat-tar-1-terloop` | 8 | 60 | 0.47 | 0.30 |
| `hiv-2-tat-tar-2` | 30 | 60 | 0.45 | 0.32 |
| `hiv-2-tat-tar-2-3bp` | 24 | 60 | 0.45 | 0.33 |
| `hiv-2-tat-tar-2-6bp` | 18 | 60 | 0.38 | 0.32 |
| `hiv-2-tat-tar-2-uppstemloop` | 16 | 60 | 0.44 | 0.42 |
| `hiv-2-tat-tar-2-terloop` | 8 | 60 | 0.47 | 0.22 |
| `hiv-1-tar-1` | 29 | | 0.33 | |
| `hiv-2-tar-2` | 30 | | 0.38 | |
| `hiv-2-tar-2-rerun` | 30 | | 0.37 | |
| `hiv-tat` | | 60 | 0.45 | |

## Sequences

TAR, full length:

```
TAR-1  GGCAGAUCUGAGCCUGGGAGCUCUCUGCC      29 nt
TAR-2  GGCAGAUUGAGCCCUGGGAGGUUCUCUGCC     30 nt
```

Truncations. `3bp` and `6bp` remove that many base pairs from the lower stem,
`uppstemloop` keeps only the upper stem loop, `terloop` keeps only the terminal
loop:

```
TAR-1  3bp           AGAUCUGAGCCUGGGAGCUCUCU      23 nt
TAR-1  6bp           UCUGAGCCUGGGAGCUC            17 nt
TAR-1  uppstemloop   GAGCCUGGGAGCUC               14 nt
TAR-1  terloop       CCUGGGAG                      8 nt

TAR-2  3bp           AGAUUGAGCCCUGGGAGGUUCUCU     24 nt
TAR-2  6bp           UUGAGCCCUGGGAGGUUC           18 nt
TAR-2  uppstemloop   GAGCCCUGGGAGGUUC             16 nt
TAR-2  terloop       CCUGGGAG                      8 nt
```

The two terloop constructs are the same sequence, so those two systems are
identical.

Tat, identical in every complex:

```
ACEMEPVDPRLEPWKHPGSQPKTACTNCYCKKCCFHCQVCFITKALGISYGRKKRRQRRR   60 res
```

Note the leading `ACE`. In 6CYT that is an acetyl capping group, not three
residues, so these models carry three extra residues ahead of Tat's actual
`MEP` start. It is the same in every construct, so comparisons between them
are unaffected, but absolute values and residue numbering shift by three.

## License

Predicted structures are AlphaFold Server Output under the terms in
`predicted/terms_of_use.md`, not the repository MIT license. Experimental
structures are public domain. See the root README.
