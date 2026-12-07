# Ambidextrous moving sofa upper bound 1.7268

Kairui Feng (SII & Tongji)

The unit-width Z-corridor constant satisfies C₄₁ᵦ ≤ 4317/2500 = 1.7268.
The exact improvement over Pinho's 1.727 is 1/5000. The certificate keeps
Pinho's complementary angles and the seven-dimensional placement root.
It adds 281,118 midpoint bisections. Both exact C/GMP engines accept the
complete 2,914,790-leaf partition. The unrestricted-motion reduction and
the supporting area inequalities are unrefereed.

OpenAI Codex assisted with refining the partition, independently checking
the mathematics and exact replay, and drafting. Kairui Feng is the human
contributor responsible for verification.

[Proof and root arithmetic](PROOF.md) · [Kirschenman's original proof and checker](https://github.com/willk30/optimization-certificates/tree/621a2b015a687491d4b30f5d428d61a380baf2cf/c41b-upper) · [Pinho's earlier proof and refinement](https://github.com/rpinho/math-certificates/tree/ef20ed5c219ae9bc4511626b89e01aa122f3a0f5/c41b/upper-round1)

## Reproduction

Use Python 3.9 or newer, a C11 compiler supporting signed 128-bit integers,
and GMP development headers. Set TAO_GMP_PREFIX if GMP is installed outside
the compiler's default paths.

~~~sh
shasum -a 256 -c SHA256SUMS
python3 replay/check.py cert.json --prefix-depth 7 --jobs 5
~~~

The bundled C geometry kernel is the unmodified referee implementation
released with Pinho's proof. Its MIT notice is included. The independently
run stock Kirschenman inclusion–exclusion checker and referee arithmetic
both closed every leaf. [Stock command output](audit/stock.log) · [Referee output](audit/referee.log)
