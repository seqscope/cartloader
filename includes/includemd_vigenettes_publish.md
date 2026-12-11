To share the result, upload the packaged directory to your own S3 bucket. Repeat the command above with the upload options added; finished stages are skipped, so only the upload runs:

```bash
cartloader run_together \
  <the options used above> \
  --s3-upload \
  --s3-prefix s3://your-bucket/path
```

Always give `--s3-prefix`: without it the destination is the maintainers' bucket, which you cannot write to. [Share and Publish](../docs/vignettes/publish.md) explains where the files go, the Docker form of this command and its AWS credentials, depositing on Zenodo, AI labels for the factors (`--anno`), and what is known about opening your own data in CartoScope.
