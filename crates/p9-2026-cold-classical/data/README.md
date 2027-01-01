# Cold-classical catalogue

`classicals.csv` (1650 rows, 72,024 bytes, sha256
`d81603d959a04deab2987318700517453a4ef6eeaabc2de27a385afb885a1ef6`) lists the
classical Kuiper belt objects of Volk & Van Laerhoven (2024) with:

| Column | Meaning | Source |
|---|---|---|
| `des` | designation as in the classification table (number or MPC packed provisional) | Volk & Van Laerhoven |
| `name` | name as in ApJL 994 L36 Table 1 | Siraj, Chyba & Tremaine 2025 |
| `a_au` | semimajor axis (AU, three decimals; taken as barycentric, see below) | Volk & Van Laerhoven |
| `free_i_deg` | free inclination (degrees) | Siraj, Chyba & Tremaine 2025 |
| `free_e` | free eccentricity | Siraj, Chyba & Tremaine 2025 |

Sources, both CC-BY-4.0:

- Siraj, Chyba & Tremaine 2025, "The Inner Kernel of the Classical Kuiper
  Belt", ApJL 994, L36, doi:10.3847/2041-8213/ae1ca4, machine-readable
  Table 1:
  <https://content.cld.iop.org/journals/2041-8205/994/2/L36/revision1/apjlae1ca4t1_mrt.txt>
  (186,004 bytes, sha256
  `259e61a049d8fc9b04f39111833b70b8dcbc12441e064790070eecf581658412`).
  It has free and osculating i and e and the forced vectors, but no
  semimajor axis.
- K. Volk and A. Van Laerhoven, TNO-classifications (December 2023 run),
  <https://github.com/katvolk/TNO-classifications>, Zenodo
  doi:10.5281/zenodo.10558440, file
  <https://raw.githubusercontent.com/katvolk/TNO-classifications/main/december-2023-allTNO-classifications.csv>
  (186,864 bytes, sha256
  `1091b3cb52c9543c9568d8a6cf8f7cd1d99641b3f19d49009aa283ad9a3b11cb`).
  Only the `classical` rows (1650) and their `a` are used.

Recipe: `python3 -I refresh.py [out.csv]` (standard library only) downloads
both files, checks the checksums above, and joins them. The 1650 classicals
appear in the same order in both tables; the join is by position and checked
on every row: the unpacked designation must match the L36 name (exactly, as
its leading part, in parentheses for objects numbered since December 2023, or
after an "=" for identifications), and the two osculating inclinations must
agree to 0.02 deg (largest difference 0.010 deg). The osculating
eccentricities differ by up to 0.071 (2003 FJ127) because the two tables use
different orbit fits; only the free elements of L36 enter the profiles.

The repository and Zenodo record do not state the frame or epoch of `a`.
It is taken as barycentric (the paper cuts on barycentric a). Two checks
are consistent with that and neither proves it: Albion's 43.933 AU against
JPL's heliocentric osculating 44.1 AU (SBDB, epoch JD 2461200.5), and 1345
objects at 42-47 AU against the paper's 1342.

Nothing in this directory was copied from either repository's code; only
their tabulated values are used.
