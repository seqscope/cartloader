# I am not sure whether to run with Docker or run locally. Which one should I choose?

Use this quick comparison to choose a run mode.

| Mode | Good | Bad | Best for |
|---|---|---|---|
| **Docker run** | Fastest setup; reproducible environment; fewer dependency/version issues; easier onboarding for new users | Docker install required; container startup overhead; file mounts/permissions can be confusing; less convenient for editing internals | First-time users, tutorials, shared team workflows, reproducible reruns |
| **Local run** | Direct access to local files/tools; easier debugging and profiling; no container boundary; easier to customize and extend | More setup effort; dependency conflicts are more likely; environments can drift across machines | Power users, developers, custom pipelines, tight integration with local tooling/HPC modules |

## Quick decision rule

- Choose **Docker** if your priority is getting started quickly and reproducibly.
- Choose **local** if your priority is deep customization, debugging, or development.

The `run_together` command is the same in both modes. In Docker, the differences are that your data and output directories must be mounted into the container with `-v`, paths in the command are the paths inside the container, and the memory given to Docker Desktop (macOS, Windows) caps what a run can use.

- Docker guide: [Run with Docker](../vignettes/quickstart/run_in_docker.md) (image: `hyunminkang/cartloader`)
- Local guide: [Installation](../installation.md), then [Run Locally](../vignettes/quickstart/run_locally.md)
- Ready-made scripts for both modes: [Example Scripts](../vignettes/quickstart/example_scripts.md)
- Docker-specific problems (paths, files owned by root, memory, credentials): [Troubleshooting](./troubleshooting.md)
