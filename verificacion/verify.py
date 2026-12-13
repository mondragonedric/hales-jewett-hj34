#!/usr/bin/env python3
"""verify.py - verificador INDEPENDIENTE (no comparte codigo con hj34.c).

Uso:  python verify.py archivo.txt [--colores R] [--brute]

Lee las filas de digitos (fila a tiene n-a+1 caracteres; posicion b = color de
(a, b, n-a-b)), y comprueba por definicion que ninguna tripleta de esquina
{u+k e1, u+k e2, u+k e3} es monocromatica (1<=k<=n, u en T_{n-k}).
Con --brute (solo n<=10) ademas levanta el coloreo a [3]^n y comprueba TODAS
las lineas combinatorias directamente (valida el lema de reduccion).
Si pasa, el coloreo prueba  HJ(3, R) >= n+1  (R = numero de colores usados).
"""
import sys, re, itertools, hashlib

def load(path):
    text = open(path, encoding="utf-8").read()
    toks = re.findall(r"[0-9]+", text)
    best = None
    for s in range(len(toks)):
        L = len(toks[s])
        if L < 2 or s + L > len(toks):
            continue
        if all(len(toks[s + j]) == L - j for j in range(L)):
            if best is None or L > best[0]:
                best = (L, s)
    if best is None:
        sys.exit("No encontre filas de digitos con longitudes L, L-1, ..., 1")
    L, s = best
    n = L - 1
    rows = toks[s:s + L]
    col = {}
    for a in range(n + 1):
        for b in range(n - a + 1):
            col[(a, b, n - a - b)] = int(rows[a][b])
    return n, col, "".join(rows)

def main():
    args = sys.argv[1:]
    if not args:
        sys.exit(__doc__)
    path = args[0]
    brute = "--brute" in args
    n, col, flat = load(path)
    colors = sorted(set(col.values()))
    R = len(colors)
    if "--colores" in args:
        R = int(args[args.index("--colores") + 1])
        if max(colors) >= R:
            sys.exit(f"color {max(colors)} fuera de rango para {R} colores")
    # 1) todas las celdas de T_n tienen color
    assert len(col) == (n + 1) * (n + 2) // 2, "numero de celdas incorrecto"
    # 2) tripletas de esquina
    bad = 0; total = 0
    for k in range(1, n + 1):
        m = n - k
        for x in range(m + 1):
            for y in range(m - x + 1):
                z = m - x - y
                total += 1
                c = {col[(x + k, y, z)], col[(x, y + k, z)], col[(x, y, z + k)]}
                if len(c) == 1:
                    bad += 1
                    if bad <= 5:
                        print("MONOCROMATICA:", (x, y, z), "k =", k)
    expected = (n + 2) * (n + 1) * n // 6
    assert total == expected, (total, expected)
    print(f"n={n}  colores usados={len(colors)}  tripletas={total}  monocromaticas={bad}")
    if bad:
        print("RESULTADO: INVALIDO"); sys.exit(1)
    # 3) fuerza bruta opcional sobre [3]^n
    if brute:
        if n > 10:
            sys.exit("--brute solo para n<=10")
        def colour_of(word):
            a = word.count(0); b = word.count(1); c = word.count(2)
            return col[(a, b, c)]
        lines = 0
        for root in itertools.product((0, 1, 2, 3), repeat=n):   # 3 = variable '*'
            if 3 not in root:
                continue
            cs = set()
            for letter in (0, 1, 2):
                w = tuple(letter if r == 3 else r for r in root)
                cs.add(colour_of(w))
                if len(cs) > 1:
                    break
            lines += 1
            if len(cs) == 1:
                sys.exit(f"LINEA MONOCROMATICA en {root}: el lema o el coloreo falla")
        print(f"fuerza bruta: {lines} lineas combinatorias de [3]^{n} comprobadas, ninguna monocromatica")
    print(f"sha256 de las filas: {hashlib.sha256(flat.encode()).hexdigest()[:16]}")
    print(f"RESULTADO: VALIDO  =>  HJ(3,{R}) >= {n + 1}")

main()
