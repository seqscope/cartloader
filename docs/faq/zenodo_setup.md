# What are the Zenodo token and deposition ID, and how do you get them?

[Zenodo](https://zenodo.org) is a public archive that gives each deposit a DOI. Depositing there is **not a stage of `run_together`**: after a run has finished, you upload its packaged directory (`cartl/<catalog id>/`) with the separate command [`upload_zenodo`](../reference/upload_zenodo.md). The full procedure, including the 100-file limit and the `--bin-count` step it requires, is in [Share and Publish](../vignettes/publish.md#deposit-on-zenodo).

This page explains the two Zenodo items that command asks for.

## Zenodo Token File

`CartLoader` uses the Zenodo API for uploads. To authenticate, Zenodo requires an access token.

To obtain a token:

1. Log in to [Zenodo](https://zenodo.org).
2. Open [Applications](https://zenodo.org/account/settings/applications/).
3. Click "New Token" and select scopes such as `deposit:write` and `deposit:actions`.
4. Copy the generated token.
5. Save it in a plain text file and pass that file path to `--zenodo-token`.

The token gives write access to your Zenodo account, so keep the file private (for example `chmod 600 zenodo_token.txt`). With Docker, mount the file into the container and pass the path inside the container:

```bash
docker run --rm -v ${work_dir}:/data \
  -v /path/to/zenodo_token.txt:/root/zenodo_token:ro \
  hyunminkang/cartloader:latest \
  upload_zenodo --zenodo-token /root/zenodo_token ...
```

## Zenodo Deposition ID

A deposition ID is the numeric identifier of a Zenodo deposition (dataset record). You only need one to add files to a deposition that already exists; without `--zenodo-deposition-id`, `upload_zenodo` creates a new draft and prints its ID.

If you already created one, find it in the URL, for example:

```text
https://zenodo.org/deposit/1234567
                            ^^^^^^^
                           deposition ID
```

If the ID belongs to a published record, `upload_zenodo` opens a new-version draft of it (or reuses an unsubmitted one) instead of changing the published files.

See also:

- [Share and Publish](../vignettes/publish.md)
- [Zenodo upload reference](../reference/upload_zenodo.md)
