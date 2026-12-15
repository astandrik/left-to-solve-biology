"""Exact open-wall lower certificate for the axial Exp(1) time constant.

Python 3.12 standard library. The contact loop evaluates the two oriented
faces directly on steps. No stored contact values or external input files.
See README.md for the reduction and the interpretation of the right endpoint.
"""

from fractions import Fraction as Q
from itertools import combinations
from math import factorial
import json


# All four arrays have denominator D. The probability table gives p[abs(j)].
D = 10**17
MASS = (
    39115762550942780, 18888577242635277, 8631179190972148,
    2548514476838820, 243078535118223, 114772012531720,
    10259526534649, 4197820821759, 1309446963455,
    230472112559,
)
SHIFT = (
    166954437943771760, 15658131831884290, 12758964506696450,
    8535518004355720, -4306392572579976, 492146889222602,
    167532404773025, -14419284589628, 5726941182366,
)
# Strict upper triangles, in lexicographic order on offsets -3,...,4.
Y = (
    19508210498062414, 26061434603766930, 183679445728690880,
    45645484076455023, 9284612322061667, -10197484076222353,
    1420514496374186, -192240874402180300, -310921190108033200,
    -174399807430717800, -4269747491298575, 14399618169756565,
    -893207334481179, -438283769005987700, 172495828636865880,
    24323615107929947, -10193130261381951, 1019460713915680,
    -77259318629584400, 4098333901137835, 4113064709825149,
    -810619544219148, -6740405147980685, 990196690288008,
    15156169339899, -642290272650235, 104616533745674,
    -18950399550064,
)
Z = (
    -5614780914303918, 6494802294742066, 11855088036383804,
    7764593204234545, 1335225677305105, 1220622844888961,
    -81606925127575, 39843723772182960, 77118117794168700,
    47802865453896637, 20453491785821076, 5956414321712250,
    615890285275004, 62555540359405910, 25628969408156255,
    10910631425631700, 2232608049007944, -515518308342953,
    5322716107221907, 4455074038160582, 1668444444739997,
    -197345812636712, 1355807642258275, 354797528326648,
    -37287906116633, -88403732359913, 14137205589680,
    10395017695414,
)
LAW = tuple((j, MASS[abs(j)]) for j in range(-9, 10))
SKEW = tuple(zip(combinations(range(-3, 5), 2), Y, Z, strict=True))
L = 2_111_398_000
B = Q(84_120_288_190, 10**6)
S = Q(2_376_872, 10**10)


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def messages(i, j, x):
    """Left input s_x and right input G_j s_x, sampled near height i.

    Each pair holds the input and its convolution. Left units are 1,D.
    Right units are D,D^2. Different thresholds are combined in contacts().
    """
    levels = range(i - 9, max(i + 9, j))

    def moved(t):
        return sum(mass for k, mass in LAW if t + k >= x)

    step = {t: int(t >= x) for t in levels}
    pa = {t: moved(t) for t in levels}
    b = {t: moved(t) if t >= j else 0
         for t in range(levels.start - 9, levels.stop + 9)}
    pb = {t: sum(mass * b[t + k] for k, mass in LAW) for t in levels}
    return (step, pa), (b, pb)


def face(i, j, exterior, neighbor):
    """D^4 times B_ij. A blank neighbor with j=i gives an open end."""
    a, pa = exterior
    b, pb = neighbor
    total = 2 * D * pa[i] * pb[i]
    for (u, w), y, z in SKEW:
        t, r = i + u, i + w
        total += 4 * y * (pa[t] * pb[r] - pa[r] * pb[t])
        total += 4 * D**2 * z * (a[t] * b[r] - a[r] * b[t])
    # Each crossing of the cutoff contributes in BOTH orders.
    for k, c in enumerate(SHIFT, 1):
        for t in range(i - k, i):
            total -= c * (pa[t] * pb[t + k] + pa[t + k] * pb[t])
    for t in range(i, j):
        total += 4 * D * (j - t) * pa[t] * pb[t]
    return total


def contacts(d):
    """Yield (x, y, D^4 C_{-d,0}(s_x,s_y)) for every relevant pair."""
    thresholds = range(-d - 27, 27)
    low = {x: messages(-d, 0, x) for x in thresholds}
    high = {x: messages(0, -d, x) for x in thresholds}
    for x in thresholds:
        for y in thresholds:
            first = face(-d, 0, low[x][0], low[y][1])
            other = face(0, -d, high[y][0], high[x][1])
            yield x, y, first + other


def ends():
    blank = ({t: D for t in range(-9, 9)}, {t: D**2 for t in range(-9, 9)})
    for x in range(-27, 27):
        yield x, face(0, 0, messages(0, 0, x)[0], blank)


def maximum():
    require(len(MASS) == 10 and len(SHIFT) == 9 and len(SKEW) == 28,
            "coefficient dimensions")
    require(min(MASS) >= 0 and sum(p for k, p in LAW) == D,
            "step probabilities")
    require(sum(k * p for k, p in LAW) == 0, "centering")
    # A zero message contributes zero. Include it in the maximum.
    peak = 0
    where = None
    count = 0
    for d in range(19):
        for x, y, value in contacts(d):
            count += 1
            if value > peak:
                peak, where = value, (d, x, y)
    edge = list(ends())
    require(count == 75981 and len(edge) == 54, "test counts")
    require(max(v for x, v in edge) == 0, "end maximum")
    require(where == (5, 8, 12), "peak location")
    return Q(peak, D**4)


def log1p_lower(x):
    require(x >= 0, "series domain")
    u = x / (2 + x)
    return 2 * (u + u**3 / 3 + u**5 / 5)


def lower(eta):
    sigma2 = Q(sum(k * k * p for k, p in LAW), D)
    v = Q(sum(k * c for k, c in enumerate(SHIFT, 1)), D)
    r = v + (2 * L + 2) * eta / 4
    require(0 < B < 2 * L and B**2 >= 2 * L * sigma2, "initial potential")
    require(r > 0 and S > 0, "positive denominators")
    # A positive partial sum of exp(t) already exceeds 2, hence log 2 < t.
    t = Q(6_931_471_808, 10**10)
    require(sum(t**k / factorial(k) for k in range(14)) > 2, "log 2")
    a = Q(2_376_589_568_727, 10**16)
    h = Q(2_355_005_769, 10**8)
    require(0 < a <= log1p_lower(S), "log(1+s)")
    require(34 * t - log1p_lower(Q(2**34, 8 * L) - 1) <= h, "log(8L)")
    return (a * (2 * L - B) / (2 * r) - h) / (S * L)


def main():
    q = lower(maximum())
    units = 10**12
    floor = q.numerator * units // q.denominator
    require(Q(floor, units) < q and floor == 394763709667, "lower endpoint")
    # The right endpoint is the catalogue's retained bound (Alm & Parviainen).
    print(json.dumps({"interval": [str(Q(floor, units)), "503/1000"]}))


if __name__ == "__main__":
    main()
