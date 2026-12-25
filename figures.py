"""Data for the three figures: fig_bonds.tex, fig_sv.tex and fig_binom.tex."""
import math

ALPHA = (math.sqrt(5) - 1) / 2


def dist(x):
    return abs(x - round(x))


def bond(k):
    return abs(2 * math.sin(math.pi * k * ALPHA))


def fibonacci(n):
    fib = [0, 1]
    while len(fib) <= n:
        fib.append(fib[-1] + fib[-2])
    return fib


def binomials(q):
    logs = [0.0]
    for i in range(1, q + 1):
        logs.append(logs[-1] + math.log(bond(i)))
    return math.exp(logs[q]), [math.exp(logs[q] - logs[j] - logs[q - j]) for j in range(q + 1)]


def bonds_figure():
    rho = (dist(5 * ALPHA) + dist(8 * ALPHA)) / 2
    ks = range(1, 46)
    cut = [k for k in ks if -rho <= k * ALPHA - round(k * ALPHA) < rho]
    keep = " ".join(f"({k},{bond(k):.4f})" for k in ks if k not in cut)
    red = " ".join(f"({k},{bond(k):.4f})" for k in cut)
    level = 2 * math.sin(math.pi * rho)
    with open("fig_bonds.tex", "w") as f:
        f.write(r"""\begin{tikzpicture}
\begin{axis}[width=0.95\textwidth,height=0.30\textwidth,xmin=0,xmax=46,ymin=0,ymax=2.1,
  xlabel={$k$},ylabel={$|b(k\alpha)|$},tick align=outside]
\addplot[ycomb,line width=3pt,black!40] coordinates {%s};
\addplot[ycomb,line width=3pt,red!80!black] coordinates {%s};
\addplot[dashed,black] coordinates {(0,%.4f) (46,%.4f)};
\end{axis}
\end{tikzpicture}
""" % (keep, red, level, level))
    gaps = [b - a for a, b in zip([0] + cut, cut)]
    print("cut bonds", cut, "block lengths", gaps)


def sv_figure():
    fib = fibonacci(20)
    rows = []
    for n in range(4, 21):
        s, c = binomials(fib[n])
        rows.append((n, s, sum(x * x for x in c)))
    for r in rows:
        print(r[0], fib[r[0]], "S=%.6f V=%.6f" % r[1:])
    s_pts = " ".join(f"({n},{s:.5f})" for n, s, _ in rows)
    v_pts = " ".join(f"({n},{v:.5f})" for n, _, v in rows)
    with open("fig_sv.tex", "w") as f:
        f.write(r"""\begin{tikzpicture}
\begin{axis}[width=0.95\textwidth,height=0.42\textwidth,xmin=3.5,xmax=20.5,xtick={4,6,...,20},
  xlabel={$n$},legend style={at={(0.97,0.60)},anchor=east},tick align=outside]
\addplot[mark=*,blue!70!black] coordinates {%s};
\addlegendentry{$V_{F_n}$}
\addplot[mark=square*,red!80!black] coordinates {%s};
\addlegendentry{$S_{F_n}$}
\addplot[dashed,black] coordinates {(3.5,2.43491) (20.5,2.43491)};
\addlegendentry{$\Lambda$}
\addplot[dotted,thick,black] coordinates {(3.5,2.40711) (20.5,2.40711)};
\addlegendentry{$C_1$}
\end{axis}
\end{tikzpicture}
""" % (v_pts, s_pts))


def binom_figure():
    fib = fibonacci(12)
    q = fib[12]
    _, c = binomials(q)
    six = [0, fib[9], fib[10], fib[11], 2 * fib[10], q]
    rest = " ".join(f"({j},{c[j] ** 2:.5f})" for j in range(q + 1) if j not in six)
    marked = " ".join(f"({j},{c[j] ** 2:.5f})" for j in six)
    low, mid = 1 / 4.72102 ** 2, 1 / 2.407115 ** 2
    print("q", q, "six", six, "c^2", [round(c[j] ** 2, 5) for j in six],
          "sum of six", round(sum(c[j] ** 2 for j in six), 5), "V", round(sum(x * x for x in c), 5))
    with open("fig_binom.tex", "w") as f:
        f.write(r"""\begin{tikzpicture}
\begin{axis}[width=0.95\textwidth,height=0.38\textwidth,xmin=-4,xmax=%d,ymin=0,ymax=1.08,
  xlabel={$j$},ylabel={$c_j^2$},xtick={%s},tick align=outside]
\addplot[ycomb,line width=1.2pt,black!45] coordinates {%s};
\addplot[ycomb,line width=1.2pt,red!80!black,mark=*,mark size=1.4pt] coordinates {%s};
\addplot[dashed,black] coordinates {(-4,%.5f) (%d,%.5f)};
\addplot[dotted,thick,black] coordinates {(-4,%.5f) (%d,%.5f)};
\end{axis}
\end{tikzpicture}
""" % (q + 4, ",".join(map(str, six)), rest, marked, mid, q + 4, mid, low, q + 4, low))


bonds_figure()
sv_figure()
binom_figure()
