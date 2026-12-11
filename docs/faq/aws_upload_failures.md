# Why did my AWS upload fail, and how can I fix it?

If the upload stage of `run_together --s3-upload` fails, it is usually one of the issues below. The stage uploads each packaged sample directory with `aws s3 sync`; [Share and Publish](../vignettes/publish.md#upload-to-aws-s3) describes the stage and its options.

The upload is the last stage, so nothing is lost when it fails: fix the cause and repeat the same command. Completed stages are skipped.

| What you see | Go to |
|---|---|
| `Unable to locate credentials`, `ExpiredToken`, invalid token | [1](#1-aws-credentials-are-missing-or-invalid) |
| `AccessDenied` | [2](#2-permission-denied-on-bucketprefix) |
| The upload succeeded but the files are not where you expected | [3](#3-wrong-s3-destination-path) |
| `... is listed in the catalog but missing; not uploading` | [4](#4-input-directorycatalog-problems) |
| Works on your machine, fails in Docker | [5](#5-docker-run-cannot-see-aws-credentials) |
| `Could not connect to the endpoint URL`, timeouts | [6](#6-region-endpoint-or-network-issues) |

## 1) AWS credentials are missing or invalid

Common messages:

- `Unable to locate credentials`
- `The security token included in the request is invalid`
- `ExpiredToken`

Checks:

```bash
aws sts get-caller-identity
aws configure list
```

Fix:

- Configure credentials (`aws configure`) or set `AWS_ACCESS_KEY_ID`, `AWS_SECRET_ACCESS_KEY`, and (if needed) `AWS_SESSION_TOKEN`.
- If you use temporary credentials, refresh them before running upload.
- If your credentials are under a named AWS CLI profile, pass it with `--aws-profile` (default: `default`).

## 2) Permission denied on bucket/prefix

Common messages:

- `AccessDenied`
- `An error occurred (AccessDenied) when calling ...`

Checks:

```bash
aws s3 ls s3://your-bucket/
aws s3 ls s3://your-bucket/your-prefix/
```

Fix:

- **Check that the destination is your own bucket.** Without `--s3-prefix`, the upload goes to `s3://cartostore/data`, the maintainers' bucket, and anyone without write access to it gets `AccessDenied`. Pass `--s3-prefix s3://your-bucket/your-prefix`.
- Ensure IAM policy allows at least `s3:ListBucket`, `s3:PutObject`, and `s3:GetObject` on the target bucket/prefix.
- Confirm bucket policy does not block your principal.

## 3) Wrong S3 destination path

Common issue:

- Upload appears to "succeed" but files are not where you expected.

Fix:

- Files go to `<s3-prefix>/batch=<batch>/<collection>/<catalog id>/`. Verify `--s3-prefix` is a full S3 URI like `s3://bucket/path` (default: `s3://cartostore/data`, the maintainers' bucket).
- `--batch` defaults to the current `YYYY_MM`, so a rerun in a later month uploads to a new batch; pass the original `--batch` to update the earlier upload.
- `--collection` names the directory under the batch. If you did not set it, it is the name of the folder that contains `--out-dir` for a one-sample run, the `--out-dir` name for a joint run, and the `--out-root` name for an `--out-root` run.
- To see the exact destination without uploading, add `--dry-run` to the command and read the `aws s3 sync` line. To list what is there: `aws s3 ls s3://your-bucket/your-prefix/ --recursive | head`.

## 4) Input directory/catalog problems

Common messages:

- `ERROR: <file> is listed in the catalog but missing; not uploading`
- Missing `catalog.yaml`

Fix:

- The upload fails, before sending anything, if a file listed in the catalog is missing locally. Confirm packaging finished: the packaged directory `cartl/<catalog id>/` holds `catalog.yaml` and the PMTiles it lists.
- If packaging did not finish, rerun the same command; completed stages are skipped.

## 5) Docker run cannot see AWS credentials

If local `aws` works but Docker upload fails, credentials may not be available inside the container.

Fix:

- Mount the credentials read-only into the container, e.g. `-v ${HOME}/.aws:/root/.aws:ro`, or pass the required `AWS_*` env vars.
- The `aws` binary is built into the `hyunminkang/cartloader` image; elsewhere, set its path with `--aws`.

```bash
docker run --rm -v ${work_dir}:/data -v ${HOME}/.aws:/root/.aws:ro hyunminkang/cartloader:latest \
    run_together ... --s3-upload --collection my-collection --s3-prefix s3://your-bucket/your-prefix
```

## 6) Region, endpoint, or network issues

Common messages:

- `Could not connect to the endpoint URL`
- timeout/name resolution errors

Fix:

- Verify internet/VPN/proxy settings.
- Check bucket region and AWS CLI region configuration.

## Minimal preflight before upload

```bash
aws sts get-caller-identity
aws s3 ls s3://your-bucket/
```

If both pass, retry by rerunning the same `run_together` command with `--s3-upload`. Completed stages are skipped, so it resumes at the upload, and files already on S3 with the same size and not older than the local copy are not sent again:

```bash
cartloader run_together ... --s3-upload --collection my-collection --s3-prefix s3://your-bucket/your-prefix
```

See also:

- [Share and Publish](../vignettes/publish.md)
- [`run_together` reference](../reference/run_together.md)
- [AWS upload reference](../reference/upload_aws.md)
- [Troubleshooting](./troubleshooting.md)
