# Original code

Bauwens publishes the programs and data of some of the book's examples, one zip file per example. The programs are in GAUSS (`.prg`, `.g`); `Ch9Money/Bmbook.dat` is a command file for BRP, the authors' old Fortran Bayesian regression program (the executable `Brp.exe` in the zip is not copied). Each folder keeps the authors' `Readme.txt` and the `.OUT` files that hold the programs' printed results, which the read-me files cite as the book's numbers. The data files themselves are downloaded by `bld_data.py`.

The code this book's StatsPAI version was written against, as published at the sources below. It is here to be read side by side with the chapter scripts one folder up; nothing in this repository imports it.

Sources:

- <https://perso.uclouvain.be/luc.bauwens/Bayes/Ch7CDA.zip>
- <https://perso.uclouvain.be/luc.bauwens/Bayes/Ch7ARCH.zip>
- <https://perso.uclouvain.be/luc.bauwens/Bayes/Ch9Money.ZIP>
- <https://perso.uclouvain.be/luc.bauwens/Bayes/Ch9Imports.ZIP>
- <https://perso.uclouvain.be/luc.bauwens/Bayes/AppendixB.zip>
- <https://perso.uclouvain.be/luc.bauwens/Bayes/Ch8.zip>

Licence: no licence stated (all rights reserved by the authors).

The files are copied unchanged from the sources above so that they can be read next to the StatsPAI version. The copyright stays with their authors; this repository's licence does not cover them. If you hold the rights to any of them and want it removed, please open an issue.

To refresh them from the sources:

```bash
python tools/fetch_original.py books/bauwens-bayesian-dynamic
```

35 files as of 2026-12-07.
