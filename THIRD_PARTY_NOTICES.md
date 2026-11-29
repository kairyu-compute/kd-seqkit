# Third-Party Notices for KishuSeq 0.1.0rc1

KishuSeq is an optimized derivative flavor of upstream **SeqKit v2.14.0**
(`shenwei356/seqkit`, commit `facf0f7120483f9e39725c66dd83f5f14e048afd`),
distributed under the MIT License.

## Upstream SeqKit Attribution

Copyright (c) 2016-2026 Wei Shen, 2019 Oxford Nanopore Technologies.
Licensed under the MIT License. See `LICENSE` in the repository root.

## Additional Attribution Requirements

- **Freetype-Go** (`github.com/golang/freetype`): dual-licensed under the
  FreeType License (FTL) or GNU General Public License v2+. KishuSeq elects the
  permissive FreeType License (FTL). Portions of this software are copyright
  The FreeType Project (www.freetype.org). All rights reserved.
- **svgo** (`github.com/ajstarks/svgo`): licensed under Creative Commons
  Attribution 4.0 International (CC-BY-4.0), Anthony Starks.

## Rust Crate Dependencies (`crates/kishuseq-core`)

All 18 Cargo packages (17 external crates plus `kishuseq-core`) use permissive
open-source licenses (0 GPL, AGPL, or LGPL dependencies).

| Crate | Version | License |
| --- | --- | --- |
| `cc` | 1.12.0 | MIT OR Apache-2.0 |
| `crossbeam-deque` | 0.8.8 | MIT OR Apache-2.0 |
| `crossbeam-epoch` | 0.9.21 | MIT OR Apache-2.0 |
| `crossbeam-utils` | 0.8.23 | MIT OR Apache-2.0 |
| `either` | 1.19.0 | MIT OR Apache-2.0 |
| `find-msvc-tools` | 0.1.16 | MIT OR Apache-2.0 |
| `flate2` | 1.1.11 | MIT OR Apache-2.0 |
| `hashbrown` | 0.15.5 | MIT OR Apache-2.0 |
| `itoa` | 1.0.19 | MIT OR Apache-2.0 |
| `kishuseq-core` | 0.1.0-rc.1 | MIT |
| `libdeflate-sys` | 1.26.1 | Apache-2.0 (wraps MIT `libdeflate`) |
| `libdeflater` | 1.26.1 | Apache-2.0 |
| `memchr` | 2.8.3 | Unlicense OR MIT |
| `rayon` | 1.12.0 | MIT OR Apache-2.0 |
| `rayon-core` | 1.13.0 | MIT OR Apache-2.0 |
| `shlex` | 2.0.1 | MIT OR Apache-2.0 |
| `twox-hash` | 2.1.5 | MIT |
| `zlib-rs` | 0.6.9 | Zlib |

## Compiled Go Module Dependencies (`./seqkit`)

All 52 compiled Go modules linked into `kishuseq` use permissive licenses
(0 copyleft-only dependencies).

| Module | Version | License |
| --- | --- | --- |
| `codeberg.org/go-fonts/liberation` | v0.6.0 | BSD-3-Clause |
| `codeberg.org/go-latex/latex` | v0.3.0 | BSD-3-Clause |
| `codeberg.org/go-pdf/fpdf` | v0.12.0 | MIT |
| `git.sr.ht/~sbinet/gg` | v0.8.0 | MIT |
| `github.com/VividCortex/ewma` | v1.2.0 | MIT |
| `github.com/acarl005/stripansi` | v0.0.0-20180116102854-5a71ef0e047d | MIT |
| `github.com/ajstarks/svgo` | v0.0.0-20211024235047-1546f124cd8b | CC-BY-4.0 |
| `github.com/araddon/dateparse` | v0.0.0-20210429162001-6b43995a97de | MIT |
| `github.com/biogo/biogo` | v1.0.4 | BSD-3-Clause |
| `github.com/biogo/hts` | v1.4.5 | BSD-3-Clause |
| `github.com/botond-sipos/thist` | v1.1.0 | MIT |
| `github.com/cespare/xxhash/v2` | v2.3.0 | MIT |
| `github.com/clipperhouse/uax29/v2` | v2.7.0 | MIT |
| `github.com/cznic/sortutil` | v0.0.0-20181122101858-f5f958428db8 | BSD-3-Clause |
| `github.com/dsnet/compress` | v0.0.1 | BSD-3-Clause |
| `github.com/dustin/go-humanize` | v1.0.1 | MIT |
| `github.com/edsrzf/mmap-go` | v1.2.0 | BSD-3-Clause |
| `github.com/elliotwutingfeng/asciiset` | v0.0.0-20260801111138-45c5fff54b41 | BSD-3-Clause |
| `github.com/fsnotify/fsnotify` | v1.10.1 | BSD-3-Clause |
| `github.com/golang/freetype` | v0.0.0-20170609003504-e2365dfdc4a0 | FTL (dual FTL / GPL-2.0+) |
| `github.com/google/uuid` | v1.6.0 | BSD-3-Clause |
| `github.com/iafan/cwalk` | v0.0.0-20210125030640-586a8832a711 | MIT |
| `github.com/klauspost/compress` | v1.19.2 | MIT |
| `github.com/klauspost/pgzip` | v1.2.6 | MIT |
| `github.com/logrusorgru/aurora` | v2.0.3+incompatible | Unlicense |
| `github.com/mattn/go-colorable` | v0.1.15 | MIT |
| `github.com/mattn/go-isatty` | v0.0.24 | MIT |
| `github.com/mattn/go-runewidth` | v0.0.28 | MIT |
| `github.com/mitchellh/go-homedir` | v1.1.0 | MIT |
| `github.com/pierrec/lz4/v4` | v4.1.29 | BSD-3-Clause |
| `github.com/pkg/errors` | v0.9.1 | BSD-2-Clause |
| `github.com/shenwei356/bio` | v0.15.2 | MIT |
| `github.com/shenwei356/breader` | v0.3.2 | MIT |
| `github.com/shenwei356/bwt` | v0.6.1 | MIT |
| `github.com/shenwei356/go-logging` | v0.0.0-20171012171522-c6b9702d88ba | BSD-3-Clause |
| `github.com/shenwei356/natsort` | v0.0.0-20220117010048-580176ad49fb | BSD-3-Clause |
| `github.com/shenwei356/stable` | v0.3.0 | MIT |
| `github.com/shenwei356/util` | v0.5.6 | MIT |
| `github.com/shenwei356/xopen` | v0.4.0 | MIT |
| `github.com/smallfish/simpleyaml` | v0.1.0 | BSD-3-Clause |
| `github.com/spf13/cobra` | v1.10.2 | Apache-2.0 |
| `github.com/spf13/pflag` | v1.0.10 | BSD-3-Clause |
| `github.com/twotwotwo/sorts` | v0.0.0-20160814051341-bf5c1f2b8553 | BSD-3-Clause |
| `github.com/ulikunitz/xz` | v0.5.16 | BSD-3-Clause |
| `github.com/vbauerster/mpb/v5` | v5.4.0 | Unlicense |
| `golang.org/x/crypto` | v0.55.0 | BSD-3-Clause |
| `golang.org/x/image` | v0.45.0 | BSD-3-Clause |
| `golang.org/x/sys` | v0.47.0 | BSD-3-Clause |
| `golang.org/x/term` | v0.45.0 | BSD-3-Clause |
| `golang.org/x/text` | v0.41.0 | BSD-3-Clause |
| `gonum.org/v1/plot` | v0.17.0 | BSD-3-Clause |
| `gopkg.in/yaml.v2` | v2.4.0 | Apache-2.0 |
