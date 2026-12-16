
## Install

Each archive holds one binary, `bin/gatk`, plus the licences. The Linux binaries need
glibc 2.17 or later (any Linux of the last ten years); the macOS one needs Apple silicon.

```sh
v=@TAG@
t=x86_64-unknown-linux-gnu   # or aarch64-unknown-linux-gnu, aarch64-apple-darwin
curl -fLO https://github.com/IPNP-BIPN/gatk-rs/releases/download/$v/gatk-rs-$v-$t.tar.gz
curl -fLO https://github.com/IPNP-BIPN/gatk-rs/releases/download/$v/gatk-rs-$v-$t.tar.gz.sha256
shasum -a 256 -c gatk-rs-$v-$t.tar.gz.sha256
tar xzf gatk-rs-$v-$t.tar.gz
export PATH=$PWD/gatk-rs-$v-$t/bin:$PATH
gatk --version
```

`gatk <Tool> <arguments>` takes GATK's own arguments. `SHA256SUMS` lists every archive's checksum.
Replacing `gatk` in a WDL or Cromwell pipeline: docs/drop-in.md in the repository.
