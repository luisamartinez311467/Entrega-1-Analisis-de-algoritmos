import timeit, random, hmm

A = {'H': {'H':0.5, 'L':0.5},
     'L': {'H':0.4, 'L':0.6}}
B = {'H': {'A':0.2,'C':0.3,'G':0.3,'T':0.2},
     'L': {'A':0.3,'C':0.2,'G':0.2,'T':0.3}}
pi = {'H':0.5, 'L':0.5}
states = ['H','L']
alphabet = ['A','C','G','T']

def forward_py(seq):
    alpha = {s: pi[s]*B[s][seq[0]] for s in states}
    for x in seq[1:]:
        nxt = {}
        for sj in states:
            ssum = sum(alpha[si]*A[si][sj] for si in states)
            nxt[sj] = ssum * B[sj][x]
        alpha = nxt
    return sum(alpha.values())

def random_seq(n=5000):
    return ''.join(random.choice(alphabet) for _ in range(n))

m = hmm.HMM()
seq = random_seq(5000)

t_cpp = timeit.timeit('m.evaluar(seq)', number=20, globals=globals())
t_py  = timeit.timeit('forward_py(seq)', number=20, globals=globals())

print(f"C++/SWIG Forward: {t_cpp:.3f} s (20 runs)")
print(f"Python puro Forward: {t_py:.3f} s (20 runs)")
print(f"Speedup ≈ {t_py/t_cpp:.2f}x (estimado)")
