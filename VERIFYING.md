# Verify Paper I, version 1.0

Use the ZIP attached to the release for the archive check. The extracted repository has its own file manifest. Either check can be performed without installing the research software.

## Verify the release ZIP

Keep the two files below in the same directory. Use a trusted copy of the checksum file.

- `Paper_I_Publication_Package_v1.0_2026-12-31.zip`
- `Paper_I_Publication_Package_v1.0_2026-12-31_SHA256.txt`

Run the command for your system **before extracting the ZIP**.

```sh
# macOS
shasum -a 256 -c Paper_I_Publication_Package_v1.0_2026-12-31_SHA256.txt

# Linux
sha256sum -c Paper_I_Publication_Package_v1.0_2026-12-31_SHA256.txt
```

A successful check prints the archive name followed by `OK`. If it fails, check that both downloads have the same version and the original filenames. Download fresh copies from the release if necessary.

Keep the original ZIP intact. Recompressing its contents or downloading an automatically generated source archive from GitHub can produce different ZIP bytes even when every extracted file matches.

## Verify a detached timestamp

When available, place `Paper_I_Publication_Package_v1.0_2026-12-31.zip.ots` beside the original ZIP. The proof is distributed separately. This archive makes no claim that a timestamp has already been confirmed.

Use the [OpenTimestamps verification page](https://opentimestamps.org/) or the [official command-line client](https://github.com/opentimestamps/opentimestamps-client). The command-line verification procedure uses a local Bitcoin Core node. With the client configured, run

```sh
ots verify Paper_I_Publication_Package_v1.0_2026-12-31.zip.ots
```

A pending calendar receipt still awaits confirmation. Keep the original receipt, work on a copy, and run the following commands once the commitment has been recorded.

```sh
ots upgrade Paper_I_Publication_Package_v1.0_2026-12-31.zip.ots
ots verify Paper_I_Publication_Package_v1.0_2026-12-31.zip.ots
```

A verified timestamp provides evidence that the specified bytes existed by the attested time. Authorship, historical priority and scientific correctness require separate evidence.

### For release maintainers

Create the detached receipt once for the exact ZIP after checking its digest. If a receipt already exists, keep it and use the verification procedure above.

```sh
ots stamp Paper_I_Publication_Package_v1.0_2026-12-31.zip
```

Publish the unchanged ZIP, its checksum and the separate proof as release assets. Copy the **extracted contents**, including `.gitignore` and `.gitattributes`, into the repository root for browsing. Keep the ZIP and its detached files outside that tree.

## Verify the extracted files

In a clean extraction or a checkout of the release version, change to the directory containing `README.md`. Run the check before rebuilding the PDFs or running Python.

```sh
# macOS
shasum -a 256 -c SHA256SUMS

# Linux
sha256sum -c SHA256SUMS
```

The [root manifest](SHA256SUMS) lists every file in the distribution except itself. For just the research files, substitute `provenance/Research_SHA256SUMS` for `SHA256SUMS` in the same command. [Provenance](provenance/README.md) explains the historical manifests.

Then follow the [reproduction guide](REPRODUCIBILITY.md) in a working copy. Running the analysis can change figure metadata even when the numerical outputs agree exactly.
