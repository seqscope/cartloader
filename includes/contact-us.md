!!! info "Contact Us"
    Before reporting a failed run, check [Troubleshooting](../docs/faq/troubleshooting.md): it explains how to find the stage that failed and lists the common error messages with their fixes.

    To report issues or ask questions, please submit your questions or report issues via:

    *   **GitHub Issues**: [seqscope/cartloader Issues](https://github.com/seqscope/cartloader/issues)
    *   **Email Support**: [cartoscope@umich.edu ](mailto:cartoscope@umich.edu )


!!! tips "How to submit an issue"

    When reporting an issue, it'd be very helpful to include:

    - Your OS/environment (Docker or local), and the CartLoader version (the Docker image tag, or `git log -1 --oneline` in your local copy)
    - Exact command that failed, including the `--config` file if you used one
    - Full error message. Rerun the same command with `2>&1 | tee run_together.log` added at the end to save everything it prints, and attach `run_together.log`
    - The list of finished stages: the output of `ls <out-dir>/mk/`
    - A minimal reproducible input if possible
