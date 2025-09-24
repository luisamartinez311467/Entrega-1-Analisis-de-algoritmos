\# HMM + SWIG (Forward \& Viterbi)



\## Comandos básicos

1\) Activar venv:

&nbsp;  .\\.venv\\Scripts\\Activate.ps1

2\) Compilar:

&nbsp;  python setup.py build\_ext --inplace

3\) Pruebas:

&nbsp;  python -m tests.test\_python

4\) Benchmark:

&nbsp;  python -m tests.benchmark

5\) Si `import hmm` falla:

&nbsp;  pip install -e .

6\) Si SWIG no encuentra sus .i:

&nbsp;  $env:SWIG\_LIB = "C:\\Program Files\\swigwin-4.3.1\\swigwin-4.3.1\\Lib"



