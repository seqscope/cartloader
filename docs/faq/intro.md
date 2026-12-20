# FAQ Overview

This section answers frequently asked questions about running `CartLoader`. If a run failed, go straight to [Troubleshooting](./troubleshooting.md).

{% include-markdown "../../includes/contact-us.md" %}

---

## Where do I start?

Every analysis is one [`run_together`](../reference/run_together.md) command. Which page to follow depends on what you have:

| You have | Use | Read |
|---|---|---|
| Nothing installed; you want to see it work | The two quick-start examples | [Get Started](../vignettes/quickstart/intro.md) |
| One sample | `--out-dir` and `--id`, with `--in-dir` or the file options | [Single Sample guide](../vignettes/pipelines/run_together.md) |
| Several samples that should share one model, so factors are comparable across samples | A sample sheet (`--samples`) with `--out-dir` | [Multiple Samples guide](../vignettes/pipelines/run_together_multi.md) |
| Several unrelated samples, each with its own model, in one command | A sample sheet (`--samples`) with `--out-root` | [Multiple Samples guide](../vignettes/pipelines/run_together_multi.md) |
| A platform without a built-in profile | `--platform generic` | [Generic tutorial](../vignettes/subregion_tutorials/generic.md), [Unsupported platform](./unsupported_platform.md) |

New to the terms (stage, factor, hexagon width, model, catalog)? Read [How the Pipeline Works](../vignettes/concepts.md).

## Troubleshooting
*   [Something failed. How do I find out what, and fix it?](./troubleshooting.md)
*   [What is not documented yet?](./known_gaps.md)

## Choosing How to Run
*   [I am not sure whether to run with Docker or run locally. Which one should I choose?](./choose_run_mode.md)
*   [Which page should I read for my platform?](./choose_platform.md)
*   [My platform is not in the supported list. Can I still use `CartLoader`?](./unsupported_platform.md)

## Basics
*   [How do I define scaling (`--units-per-um`)?](./define_units_per_um.md)
*   [What is `FICTURE` and `punkst`?](./ficture.md)
*   [Why use Multi‑Sample FICTURE Analysis?](./why_multi-sample.md)
*   [How do I decide orientation for background image import?](./background_image_orientation.md) (how-to: [Background Images](../vignettes/images.md))
*   [What are the Zenodo token and deposition ID, and how do you get them?](./zenodo_setup.md) (how-to: [Share and Publish](../vignettes/publish.md))
*   [Why did my AWS upload fail, and how can I fix it?](./aws_upload_failures.md)

## Execution Tips
*   [How do I resume a run, or rerun everything from scratch?](./restart_or_resume.md)
*   [How do I customize one stage of the pipeline?](./choose_interface.md) (recipes: [Customizing a Run](../vignettes/customize.md))
*   [How can I speed up runs safely?](./speed_up_runs.md)
*   [Where are outputs written, and which files should I keep?](./find_outputs.md) (in depth: [Understanding Your Results](../vignettes/results.md))
