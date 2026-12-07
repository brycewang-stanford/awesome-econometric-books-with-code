# Murnane and Willett, *Methods Matter* — data and original code

<img src="cover.jpg" alt="Cover of Methods Matter" width="180" align="right">

Richard J. Murnane and John B. Willett, *Methods Matter: Improving Causal
Inference in Educational and Social Science Research* (Oxford University
Press, 2011). Examples: <https://stats.oarc.ucla.edu/other/examples/methods-matter/>

**Status: groundwork only.** The book's data and the example code are in
place; the StatsPAI version of its examples and the check against Stata 18
are not written yet.

**Porting plan:** [`PORTING.md`](PORTING.md) lists the chapters to write, each example with its original code, data, StatsPAI function and Stata command, and this book's pitfalls. The general instructions are in the repository's [`PORTING.md`](../../PORTING.md).

## Data

```bash
pip install -r ../../requirements.txt
python mwm_data.py      # downloads the data once into ~/.cache/mwm-data
```

```python
from mwm_data import read
df = read("ch4_nyvoucher")
```

UCLA's Office of Advanced Research Computing distributes the book's data with
the authors' permission: one zip file of Stata data sets
(<https://stats.oarc.ucla.edu/wp-content/uploads/2016/02/stata_data.zip>).
[`mwm_data.py`](mwm_data.py) downloads it once into `~/.cache/mwm-data`
(or `$MWM_CACHE`). UCLA's certificate chain ends in a root that macOS's
`/etc/ssl/cert.pem` lacks; when Python refuses it, the module takes the
Wayback Machine's copy of the same zip file (snapshot of 27 July 2024).

| Data set | Chapter | Rows × cols |
|---|---|---|
| `ch4_nyvoucher` | 4: New York Scholarship Program, vouchers and achievement | 521 × 4 |
| `ch7_sfa` | 7: Success for All, randomized by school | 2,334 × 6 |
| `ch8_dynarski` | 8: Dynarski, Social Security student benefit and college | 3,986 × 8 |
| `ch9_angrist` | 9: Angrist and Lavy, class size (Maimonides' rule) | 2,019 × 4 |
| `ch10_dee` | 10: Dee, college attendance and civic engagement | 9,227 × 8 |
| `ch11_colombia_voucher` | 11: Colombia PACES secondary-school vouchers | 1,171 × 6 |
| `ch12_catholic` | 12: Catholic high schools and achievement (NELS:88) | 5,671 × 25 |

## Original code

[`original/`](original/): the book has no code files of its own. These are
UCLA's textbook-example pages, written with the authors' help, saved as text
(commands with their output): `stata/` for chapters 4 and 7–12, `sas/` for
chapters 4 and 7–11. 13 files.

## Gaps

- UCLA has pages and data for chapters 4 and 7–12 only; any analyses in the
  other chapters have no published data or code.
- UCLA also offers the data in SAS format (`sas_mm_data.zip`); it is not
  used.
