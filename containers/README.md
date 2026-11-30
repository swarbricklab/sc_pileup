# Containers

sc_pileup replaced the monolithic `Demuxafy.sif` with focused, pinned containers
(see `config.yaml` → `containers:`). The `cellsnp`, `popscle`, `samtools` and
`bcftools` images carry the versions `Demuxafy.sif` shipped. Two images differ
from it. `souporcell` carries vartrix 1.1.22, minimap2 2.26 and samtools 1.9,
where `Demuxafy.sif` carries vartrix 1.1.3, minimap2 2.7 and samtools 1.15.
`samtools_depth` is samtools 1.22, for the covered-variant scan, which writes
the same records as souporcell's samtools 1.9 + bedtools pass. samtools 1.15
gives that output 11 to 38 times more slowly on panels of about 200,000 sites
and 13 per cent more slowly on a 6-million-site panel; 1.16 to 1.21 were not
timed.

| logical name | image | source |
|---|---|---|
| `cellsnp`    | `quay.io/biocontainers/cellsnp-lite:1.2.2--hb0d9459_3` | public biocontainer |
| `samtools`   | `quay.io/biocontainers/samtools:1.15--h1170115_1`      | public biocontainer |
| `samtools_depth` | `quay.io/biocontainers/samtools:1.22--h96c455f_0`  | public biocontainer; optional key for the covered-variant scan only, with this image as the default in `workflow/rules/common.smk` |
| `bcftools`   | `quay.io/biocontainers/bcftools:1.13--h3a49de5_0`       | public biocontainer |
| `souporcell` | `cumulusprod/souporcell:2.5`                            | Docker Hub (minimap2 + renamer/retag + samtools/bcftools/bedtools + vartrix) |
| `popscle`    | `ghcr.io/swarbricklab/sc_pileup-popscle:da70fc78`      | **built here** (`popscle/Dockerfile`) |

Everything except `popscle` is a public image referenced directly — no build step.

## Why popscle is built here

The only public popscle biocontainer is the older `0.1beta` release, whose
`dsc-pileup` writes the per-cell UMI table in a different format than the commit
`Demuxafy.sif` used (`statgen/popscle` master `@ da70fc78`). Building that exact
commit keeps `pileup.umi.gz` byte-identical to the atlas golden. bioconda has no
package for the commit, so it needs a Dockerfile (cf. imputation's
`containers/minimac4`).

## Building + pushing popscle

The image is published to GHCR under the `swarbricklab` org. Build and push with
a token that has `write:packages` (the from-source build needs a container
runtime — Docker/Podman locally, or absconda's remote builder):

```bash
# with Docker/Podman
docker build -t ghcr.io/swarbricklab/sc_pileup-popscle:da70fc78 containers/popscle
echo "$GHCR_TOKEN" | docker login ghcr.io -u <user> --password-stdin
docker push ghcr.io/swarbricklab/sc_pileup-popscle:da70fc78

# or via absconda's remote builder (offloads the build; see swarbricklab/absconda)
absconda build --template containers/popscle/Dockerfile \
  --repository ghcr.io/swarbricklab/sc_pileup-popscle --tag da70fc78 --push
```

Tag convention: the pinned upstream commit (`da70fc78`). A future "upgrade all
tool versions" pass would re-tag against newer popscle + biocontainers and
re-bless the golden.
