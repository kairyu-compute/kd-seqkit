.PHONY: all rust go stock test clean

CARGO ?= cargo
GO ?= go
BIN ?= kishuseq
STOCK_BIN ?= stock-seqkit

all: go

rust:
	$(CARGO) build --release --manifest-path crates/kishuseq-core/Cargo.toml

go: rust
	CGO_ENABLED=1 $(GO) build -ldflags="-X main.coreDigest=$$(cksum crates/kishuseq-core/target/release/libkishuseq_core.a | awk '{print $$1}')" -o $(BIN) ./seqkit

stock:
	$(GO) build -tags purego -o $(STOCK_BIN) ./seqkit

test: rust
	$(CARGO) test --release --manifest-path crates/kishuseq-core/Cargo.toml
	CGO_ENABLED=1 $(GO) test ./seqkit/cmd/...

clean:
	$(CARGO) clean --manifest-path crates/kishuseq-core/Cargo.toml
	rm -f $(BIN) $(STOCK_BIN)
