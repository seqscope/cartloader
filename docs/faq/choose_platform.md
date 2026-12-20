# Which page should I read for my platform?

Each platform has up to three kinds of page. Read them in this order.

1. **A platform guide** shows one `run_together` command for the platform, option by option, with how to check the run. Guides for platforms with a public example start from a small downloadable dataset, so you can see the whole run work before using your own data; most of them then show a full run on the platform's standard output. Guides for platforms without a public example use placeholder paths and say at the top what was tested; those with a dedicated profile assume the platform's standard output, and the fill-in templates (below) assume only a molecule table that you describe yourself.
2. **A platform page** (under [Platforms](../reference/supported_platforms.md)) has an **Expected Input** section: the exact files, columns and units `run_together` looks for in your own data, what happens when one is missing, and what to do when your files are named or laid out differently (for example a GEO download).
3. **A guide for a full-size run**: [Single Sample](../vignettes/pipelines/run_together.md) (a whole Xenium section), [Visium HD Full Run](../vignettes/pipelines/visiumhd.md), and [Multiple Samples](../vignettes/pipelines/run_together_multi.md) (MERSCOPE sections with one shared model).

To see how a platform's defaults are set (which file, which column, which unit, which cell analysis, and why), read [How Each Platform Is Configured](../reference/platform_profiles.md).

## Platforms with a dedicated profile

`--platform <name>` is all the platform-specific configuration these need.

| Platform | `--platform` | Platform guide | Example data in the guide | Platform page |
|---|---|---|---|---|
| 10x Xenium | `10x_xenium` | [Xenium](../vignettes/subregion_tutorials/xenium.md) | yes | [10x Xenium](../reference/platforms/xenium.md) |
| Vizgen MERSCOPE (MERFISH) | `merfish` | [MERSCOPE](../vignettes/subregion_tutorials/merscope.md) | yes | [MERSCOPE](../reference/platforms/merscope.md) |
| 10x Atera | `10x_atera` | [10x Atera](../vignettes/subregion_tutorials/atera.md) | no (placeholder paths) | [10x Atera](../reference/platforms/atera.md) (a newer profile; the page says what is untested) |
| CosMx SMI | `cosmx_smi` | [CosMx SMI](../vignettes/subregion_tutorials/cosmxsmi.md) | yes | [CosMx SMI](../reference/platforms/cosmx_smi.md) |
| Seq-Scope | `seqscope` | [Seq-Scope](../vignettes/subregion_tutorials/seqscope.md) | yes | [Seq-Scope](../reference/platforms/seqscope.md) |
| 10x Visium HD | `10x_visium_hd` | [Visium HD](../vignettes/subregion_tutorials/visiumhd.md) | yes | [10x Visium HD](../reference/platforms/visium_hd.md) |
| BGI Stereo-seq | `stereoseq` | [Stereo-seq](../vignettes/subregion_tutorials/stereoseq.md) | yes | [Stereo-seq](../reference/platforms/stereoseq.md) |
| Illumina StrataMap | `illumina` | [Illumina StrataMap](../vignettes/subregion_tutorials/illumina.md) | no (placeholder paths) | [Illumina](../reference/platforms/illumina.md) |

## Platforms run through the generic profile

These have no profile of their own. They run with `--platform generic` on a table of molecules, and their file reference is the [Generic platform page](../reference/platforms/generic.md).

| Platform | How the table is read | Platform guide | Example data in the guide |
|---|---|---|---|
| Pixel-seq | `pixel_seq` ingest preset, or `--colname-transcript-*` | [Pixel-seq](../vignettes/subregion_tutorials/pixelseq.md) | yes |
| Nova-ST | `nova_st` ingest preset | [Nova-ST](../vignettes/subregion_tutorials/novast.md) | no; the preset is the only format evidence |
| Open-ST | you name the columns and the unit | [Open-ST](../vignettes/subregion_tutorials/openst.md) | no; a fill-in template |
| Salus-STS | you name the columns and the unit | [Salus-STS](../vignettes/subregion_tutorials/salus.md) | no; a fill-in template |
| STARmap PLUS (STARmap+) | you name the columns and the unit | [STARmap PLUS](../vignettes/subregion_tutorials/starmap.md) | no; a fill-in template |
| seqFISH+ | you name the columns and the unit | [seqFISH+](../vignettes/subregion_tutorials/seqfish.md) | no; a fill-in template |
| Singular G4X | you name the columns and the unit | [Singular G4X](../vignettes/subregion_tutorials/g4x.md) | no; a fill-in template |
| Any other transcript table | you name the columns and the unit | [Generic](../vignettes/subregion_tutorials/generic.md) | yes |

An **ingest preset** is a built-in set of column names and a delimiter for one platform's table. A "fill-in template" guide makes no statement about the vendor's file names, columns or units, because the CartLoader repository holds no example of that platform's data: you read them from your own files and fill them in.

## Not supported

**CODEX** (and other protein-only imaging) cannot be run by `run_together`. Every sample needs a table of transcripts, and protein imaging has none. An image can only be attached as a background layer to a sample that has transcripts ([Background Images](../vignettes/images.md)).

---

Several of the guides with example data begin from a small cropped table rather than the instrument's full output folder, so they name the input file directly and set a few things in a `--config` file. With a full output folder you normally give `--in-dir` and the platform page tells you what is picked up from it.

If your platform is in none of the tables, see:

- [My platform is not in the supported list. Can I still use `CartLoader`?](./unsupported_platform.md)
