import hmm

m = hmm.HMM()

for s in ["GGCA", "GGCACTGAA"]:
    p = m.evaluar(s)
    path = m.reconocer(s)
    print(f"Secuencia: {s}")
    print(f"  P(S|λ) ≈ {p:.7f}")
    print(f"  Ruta Viterbi: {path}")

p_ggca = m.evaluar("GGCA")
assert abs(p_ggca - 0.0038432) < 1e-4, f"P(GGCA) inesperada: {p_ggca}"
print("✔ Forward (GGCA) coincide con ~0.0038432")
