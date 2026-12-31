# Provenance of Paper I, version 1.0

The 31 December 2026 release preserves the science of the reviewed 01:35 CST manuscript. The [release ZIP](../VERIFYING.md) is the object to retain for timestamp verification. Its extracted contents form the repository tree.

## Which checksum to use

| What you have | What to check |
| --- | --- |
| Original version 1.0 ZIP | The separate `Paper_I_Publication_Package_v1.0_2026-12-31_SHA256.txt` distributed with it |
| Fresh extraction or checkout of version 1.0 | [SHA256SUMS](../SHA256SUMS) covers the full tree except that manifest itself |
| Research files from version 1.0 | [Research_SHA256SUMS](Research_SHA256SUMS) covers 87 files under their release paths |
| An earlier version 0.5 archive | Use its corresponding historical manifest and ZIP digest below |

Run the version 1.0 checks from the package root as described in [VERIFYING.md](../VERIFYING.md). The research manifest itself is the 88th item in the research set. The full manifest covers that manifest as well as the public documentation, licenses, Git configuration and historical records.

## Changes from the review archive

All 88 research items have counterparts in the release. Of these, **76 are byte-for-byte identical at the original paths**, including everything under `checks/data/`, `checks/results/` and `checks/original/`. The remaining twelve are accounted for below.

| Items | Treatment in version 1.0 |
| --- | --- |
| Manuscript PDF, LaTeX and Markdown | Updated the version labels and shortened the filenames to `Paper_I_v1.0_2026-12-31.*`. |
| Supplement PDF, LaTeX and generation template | Updated the version label, including the template used by the replay. |
| `checks/check_manuscript.py` and `checks/reproduce.py` | Removed the fixed v0.5 filename dependency and updated the driver description. The checker also compares version labels. |
| Technical README and revision notes | Updated the [technical guide](../REPRODUCIBILITY.md) for the new filenames and added a [version history](../Revision_Notes.md). The root [README](../README.md) introduces the work. |
| Replay log and research manifest | Recorded the [new run](../logs/reproduction.log) and regenerated the [research manifest](Research_SHA256SUMS) at the current paths. |

The original technical README from the 01:35 CST review ZIP is preserved verbatim as [v0.5/REPRODUCIBILITY.md](v0.5/REPRODUCIBILITY.md). The [original log](v0.5/reproduction.log) is also preserved. Use the [current instructions](../REPRODUCIBILITY.md) with the version 1.0 files.

## Checks at release

The 19 manuscript pages and seven supplement pages matched their version 0.5 counterparts in rendered comparisons at 144 dpi outside the version digits in the header. Page counts, bookmarks and link targets matched.

The full replay used `python checks/reproduce.py --replay --jobs 4` under Python 3.12.16. It checked 28,800 queries. The largest absolute deviation from a stored raw weight was below $7\times10^{-14}$. The regenerated CSV files, NumPy arrays and supplement source matched the archived release files byte for byte. The only differences under `checks/` were creation times in two PDF figures and a date and generated identifiers in the SVG. The release retains the archived figures.

## Historical archives

These digests identify the two **earlier** ZIPs. Their manifests refer to the paths in their respective version 0.5 archives. Use an extraction of the corresponding earlier archive to check those manifests.

### Review package

`Paper_I_Review_Package_v0.5_2026-12-31_0135_CST.zip`

```text
6fd6161aa9752e1835179b1b0321361b361dea3e7864f62a5d69f06aa27d854e
```

[Original review manifest](v0.5/Review_Package_SHA256SUMS) · 87 file entries

### Publication package

`Paper_I_Publication_Package_v0.5_2026-12-31.zip`

```text
fd7e1029ec54e0686668f2a9bfb58f11e2e1fd1dfdfd11849fd7bb875e50977f
```

[Original publication manifest](v0.5/Publication_Package_SHA256SUMS) · 98 file entries
