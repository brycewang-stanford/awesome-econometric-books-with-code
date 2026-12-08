# Original code

The authors' R code and notebooks for the book's examples (repository avehtari/ROS-Examples, pinned commit): one folder per example, as listed by chapter in `examples.Rmd`. The models are fitted with rstanarm's `stan_glm`; the data, also in that repository, are downloaded by `ros_data.py`.

The code this book's StatsPAI version was written against, as published at the sources below. It is here to be read side by side with the chapter scripts one folder up; nothing in this repository imports it.

Sources:

- <https://github.com/avehtari/ROS-Examples>

Licence: no licence stated (all rights reserved by the authors).

The files are copied unchanged from the sources above so that they can be read next to the StatsPAI version. The copyright stays with their authors; this repository's licence does not cover them. If you hold the rights to any of them and want it removed, please open an issue.

To refresh them from the sources:

```bash
python tools/fetch_original.py books/gelman-hill-vehtari-ros
```

210 files as of 2026-12-08.
