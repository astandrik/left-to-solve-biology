#!/usr/bin/env python3
"""A checkable current variation for the undirected square-lattice time constant.

The data originated with justinehler's 11-mask contribution, PR #1329.
This version changes all eight axial and four rim numerators. It uses a
single skew operator for the raw terms, 875 slots and the no-exit test.
See README.md for sources, the exact comparison and roundoff derivation.
"""
import base64
import hashlib
import json
import lzma
import os
import sys
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache as cache
from itertools import combinations, product

if not __debug__:
    raise RuntimeError("verification requires assertions")
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[key] = "1"
import numpy as np


def exact_table(blob):
    def obj(pairs):
        record = dict(pairs)
        assert len(record) == len(pairs)
        return record

    def reject(_):
        raise ValueError("noninteger JSON number")

    def integral(x):
        if isinstance(x, dict):
            return all(integral(v) for v in x.values())
        if isinstance(x, list):
            return all(integral(v) for v in x)
        return type(x) is int

    raw = lzma.decompress(base64.b64decode(blob, validate=True), memlimit=64 << 20)
    assert len(raw) == 132757
    assert hashlib.sha256(raw).hexdigest() == "d9b92700584a62db4b7fbd66453e246f00a9784fd392b24303699e08adbc0bb1"
    table = json.loads(raw, object_pairs_hook=obj, parse_float=reject, parse_constant=reject)
    assert integral(table)
    return table

# Signed changes in units of 10^(-17). The eight axial entries come first.
CHANGE = [
    -678543270769, -597025719377, -1031102891772, -948065034860,
    335266368900, -668669728912, 84769556253, 27192241245,
    1033631834952, 1033631834952, 1033631834952, 1033631834952,
]

# Compressed UTF-8 JSON of the fixed input tables. No executable code.
ENCODED = (
    b"/Td6WFoAAATm1rRGAgAhARYAAAB0L+Wj4gaU0ctdAD2IhCTCYmvuh4eOotbk3bd7YJFCSv6o/y5farzRoKLvG4yCfLIRkdBA"
    b"x9KLaOxPBcwAV6dJmbglLTBBt+DZ8oaommySx+tHuqFMpUz0J+v7RoL9ptgcEpNkj4HQM2G+R/CTxqfuNsjf9Xpp6Gigf0Jd"
    b"MIJsf4247kwc8NbjwcqvNiDkDDs4ERFkXcu1jRt8BWGq68qGdeyT863dp6SoWpPcOkaDAUEvGR60tr78pZu1JxjO4nx482oE"
    b"x1+dJ+ufoaOPtC2f518DZvWtJ3CviICK0K4iVILqFPTT0w9dPUwR6Xo6oDhshduHj0vG/xt2mpjxzSoMUWkqezbCTGr+rQ9S"
    b"MSLMdUvM0ZW9CgCupxKqbzY+gPmL2vubcuKaP3VclXl9VdZ35Xe5SSO2PfP8CgqXZvFb+dayfiM5JpPWVfJipSzebR72llxv"
    b"0F9FiX3HZyv8ZZl36ldr0zR8WhaVmz5ETIIsTrC7hWYhnP4tq9/tkrSykf6Kf1EaLrNhkWU5lwmKrV9YPLQWQpXnh1aqliL0"
    b"hGV+FwvQQ6grpvabn8twfW0Bd1kgfzcAa8RNdtGDyRc97RKRRS5YIea+ZpVgfOVj/fnxPfKLgl77M3bXUYJX7uGsJaBY3oIu"
    b"LQMik6WsjISo9fzLgBXivmFZ3SqlYj6egmZzRvGjHXVpWn4zKR3SMbAOcxeVyU+WGkuI4bIUdH5sSAH9/lMSYiN4BZX0VjXK"
    b"iZiH4KlxO51MHZycwzruFcJb9CtiRfkyIhrtyDpalVDp779437YELMxaOaO8z7Ne4wZB9koAk3VLpqTC+9bdEsKM8Whj33Ps"
    b"R2qseRKmyfk8oid8Zz6A7Lz/ASQ+HBZ9Au0vOb1VNv8DKPAXS9dApc/ovWuhw8AFnexFD/H7ZDZ2xI4jcR0AhpoPtJ0NtFcr"
    b"y/WCpYvXb7YQt5NKIqACzSXkko0knzimO22GFyazsYBgoVuKVRW5O8sHOhsEFzTaNWlBJ6EzxgbKrvIN8ME9U1/+7NyQln2p"
    b"cN9P/gJumgJZLjaJ+7OBRKyEKPrjC+Gkx6CmPy6pv9xHPBOJJRRr1FvygkZCBFrI9rwbw6bMTGNnjlYglCaXvk2WZyO8W5uK"
    b"3usgRyYbipAjMJScobQmmyHgF22e55l8iEGFyTY5msbt613akk60VeSjwHbkkPAeeShoD8kK3ZwRulAbLicnTdpc0JDB9IOU"
    b"f5zJTM1ciXdQFWO5rx4cfaIll/C+nmUHSkNRi9P35Hxo026bG3ST9iSqO8yyt/SmBrztGT3/yxErYZYjbU/koxexrjRIvMhZ"
    b"nrHDUZwWeNAyOWNPGVn4tV0Kz4qPFOEF+OaYr9y4IeP6c2KgRmH5IY38f5QV/C9hl0CIyq/yRfs52OoZUlnJuZ5ujid9oTSN"
    b"vMPJ1y6x3y5m1w/HpxmeIvm3WYQjKwWWrS5bpKwOwPKAZdhsznpJDVWjXFUbYYJjyu1ParnohuRUv1L9PAIT7sC+ZdtxgRci"
    b"K5fRP2FlUcc/MPNcDabq8mHQqwOEzMyge3J7lt2JLEPBGyv5EDIJWlK3tGXmNKrhHdSfZZjp5f63uBZQUH4oC1927AHW0pNw"
    b"fpt/SliQaq1oS5G3O5Pex/2rSoEJwAgYc2eDdizPpzkghT1GIPpOTkIf+rLiv5ZZJEYQZouzps6jn8fxX8f6Hq0qsjRwIPmV"
    b"DhQeY/cSbPJRultucnmjM2yhqHYhWFt51G73bys1FzZeV5NXzLH+THWcuNCduX9D0Fs20h9ZQD5vO6hvUO7eAMMoSveuqFZ1"
    b"9PSCT32w1/Wu3l/ftF/A7fLKuHxADoZJMe/yBjBG1JQ8AigQcUu9J2x/sd3f4GNj3us/DAQ+gNB/rUEjn+t0VsO7sUZ0wY2I"
    b"brvXa/HV/R90Z8QLpwg7mTW+kJEV7x6UVnWEqm36PLrFDEFebsnRxY7ABenZcp6cA7XTcFFFK5pDt5iaw0qXA+FeUXqSaP6Z"
    b"TOOhPQzgiOFvTvjQJ3xIWV5MorCPFvuMJptqSqoTorbLtCnScn4x6FhUFtPyv7VKRsFuTkcWlG4l6U/8Uml2dD5hPqPkmqQP"
    b"YVdOmzi5ghXm1MWlYrMACXtiTcZD1aHDbfMc0tg/ulyeEOKUERQwqCKoI6ipbrSEHVnYrlzlmzb5Pvl/q73YqFZ/pERe6LBF"
    b"PD2YLl2rUKTwOSCdd6UpcaiKlIKUjOD3n6ypFYB9wrNm1v/KWEp/MnuVR1qgN0H0DRRv4UjprF1kkEnGfm4dFhbe8KIQz3Z0"
    b"TPGireavpBQIvJ1OPp7lyT4u2ObiV3s9hZcSoi1Sxl2qSgpXjhSmXNJfW8zugFMTlNwpkWSgDHhMELbo+UKNBmw/1pZ5bllE"
    b"6TyEvH/mljHQ0TkY8h+y0N/oOTa8JlbwVobxqz2iN+4DMijNzpfj0atO5inkvU217cl/KKrK4wT6AQzRKmKogwQ459FIMHXR"
    b"T9JkZR5b6V8d+4H4eyqEnH88+ChLCzds+YqxD9AHQUWAJrxM/ybrL3cLrl8ZwoqUCrF44AWgOuDsj0tex1Et5cyIA6SwbrWX"
    b"SHOMOJAqU3zA7wLcnhOkmmhwosyvpRHtry6nMW4oXBhY38McvbPICQ/lVo3HPO4EDjHDarGH4ewzJShtg5N7C9CyDapfJRR1"
    b"Ylq6rkhjQlhGkt6c0Ex7v+b1kf5DE0JhrSiLtMnZy6h+f/PbLRSwycDmc4moesHk5oVRdrhenn9CcTAIgdv8dSHNbzbxByut"
    b"5lfiIhSVriRGtI6VeDubtucrHw7+WkX+sv+y9BY13fPh5+phTszzLGJrgGnd883SNaSvRLqAaPRTWC91OM4Pybi+b4W/eJnK"
    b"I6ZD//RB1gi8k0ccu5bG6+i1jyzQ1EdmKQSHS9510X4VuHn2PsJIPCynUa/IP30Jq108YUSdpqvcGjPDeoPyAVwqSFqtKz3V"
    b"xQeiaWfIAaMhS76scBWIlxCHqMn8LTeK4n5MyruUV5p2FohbYTHQ3Mo5b/XjHX4KD5Hby2hzlTo3tEjAhFpjHYvBmWRnewQA"
    b"Nqye3RB/PHHVnvEgg1wRaPtoga7csLz3G5RsNTrL7ffjCiRronMBGZoMBMQNlxWdySMgZQ62lekQEppwHoIuGqJNFQYgYT8J"
    b"WZAM9/WdUbhepqpkO68ko8VMru5HxNPJZHzPAlNjgOoOnVsLXDoEdsWoZUua6A8B6mBgcJ8B+C21O76Amm/pzTWoO5oybIwD"
    b"Vc8L+VwecMEzfxPnzM7k48EYo8RJCCeuBuhjTQwCdoMmI/+CXgAjbLU7KjT1dNZPubrq5iSuXR1ey77tbl7CQnV5M1f+JTzG"
    b"1RzG0QSWt4YAF7/OLTuiggTHDCF1mTT4mOczJIH6Iut4THUdtsYjlxys5Xgp6GJUGc22ppXWEUbgELKcGzxTlcPlxdUpfybc"
    b"mt+MwrA1Ph5f8ITqo4cHqJdiPMIMdvy1w0PxKZQv8oaukhvLuMDhiHZfX1CuRTHDyLSgCL2Bv3Ugw8Z9KghmY0jr/YZB5o8M"
    b"qzN4CSRbn0XbbLYXiwXoeFq4d8C5HEdcwS5SlW66ha3ijBsFAZavhmQ//a3cJH0ifikbwXxtZrWuRzlgf697OB8vJoKiox93"
    b"NhbPcMlq05yO1Blh/vxO497zhYUPXvYzh0xurYKyL2WHhtYCP9qWfY/3XMfgXpYs2AhQqDIhWLVfMnsz87pmwmFyfY9Rf5E1"
    b"AHgKY6h5toorfDGoeyLdRpT5yZpU29J6DJ25nUEyyCvzWICM0Jphxn7ay3kad/ETOSwIDN1zVS2UV+r3SMKwybzawltC6fhk"
    b"aaBPUHRBAScorasf8PC/Jurp4bXWZNHVj7Gb7eVK0LpcQcN7ZsV7a8nWQx63UYO3lFYjLtVjOEtBmY918AjcVmZojVoo5KNm"
    b"aw87kE6Um4jQxPJMBUEeV8hAyZ5xoQDPHLjlkwwXINTyrEDhlduSFfmRHXn1hpz2FGVu/BXRINniBKyBk1o+IQ1gD9HfC737"
    b"T35l7cyX9Qaw9Oex/JU227CpO7qT1GtHdhqe9TH+bvPiaRW5hWPp/j0BpLCiW1eKWNsspKSKqDWxrV4scuXZh+x0c5S7KomN"
    b"mgYeJdnpgN6uqJ1kt6stqkMPr1sv5h0inmpwhGSfroXxv/jzMgwDim1V8Y9YcQy36JyXyHRFibWbpVuAQRB8l0PFg+F3LYpy"
    b"llgvVMY1Iv1Z65fBPBq48IX+TXVByneosgseph9mJAwV99mp39iWVPk4ToeZX/SGT6QHOGQYei61P8wV+ph8SmNZDzQwF7Ct"
    b"atTn0GVYXAZ6Tvc3/oqe4oZ8ODwiXVez6sQpioXqPgKlhyRSJXr7YcVXSyUBNI1/nuUnWnPWqxi/OM+fDQSRD8/19MVuTjIW"
    b"7W4Z7z97oYU38xIetPjh++dnZZN+fS9okN2cNzd0gCSh8E122ZAqJkgG6NiFnlOqCXPOd3DlayfLNzCehh7GIGKGVbbLyX6M"
    b"iur+BG421gZWsucAwXXqjHAg92jUCQyYZfLd9T9TcYAuzu2lpCkZVzOAbjoIkPDADuRvY/o5V06iqPHOl7uqrXQ2auY/WRB4"
    b"Ws4gL2qqybu9D3Sx/aheyse5/Ef+YNCWCrvmI0bvRqP3Hh0XQIq041caBT+1Ln0iHv6NGkWmoJxuSguAX7lm51COyIQ3DrJW"
    b"w3Ai5450tCppbdooT+CEnSEINywpR3y/RE4HDzp3wZP7+Kw7ZQlGYiOujfv9JYglF6vJryrTONSaYq71wtyraJYrCCc39L5x"
    b"z3M0bTxTlNX0HdsvBeTFpdvPzHC+FROrd4f55ltchoIrxWtwocls7NIL5MXxsLiQnw5BtdlKK059iPyAM5U/CNEEZjTDXfNO"
    b"/wrylUhzV/bg9msBtWeTXvom4rzZfekN4fM3Uim/OINwSjNPRnSC9TxNsMGPGoLKNjWCTS9G+R22M++GxEMNmTcFJE560EPD"
    b"jh+smriBlmyeM2hSRq4KwLhAldY153tZqUU5zgREEFvku9I6bbCxL88IqASsy10DJ2zF5aD8o82Z3gljRGzs+HwFJP4blmY2"
    b"NVcrV8PaoQLMB5EjfTYQ7iAP0x6oLmKL1TkT3nbEpj4TUo6SoNbqBsncbAKGiTAObpBDJ38lF1/AtfNbpUblMCi4xRdpRWSI"
    b"MxECTgdbODpxP+q/2G6NPG1AbSQEjZIQpWW/6D+/fauJ+otdiQ5/UqYccNZ5IDT08Y3KUKMdTbBgii9m6YeX3bX9Hm1V6LXL"
    b"VbfERudEXv0Na/cwRkAcWZl85yrOIhxGTbMXOwHzA2qCTLj5Tsd5EBGBEO2Q/qvoOeTe2VPPfB6qWbbjjQC5prJ4diwWisRh"
    b"6yXeLnYLIrRPreM1E3KCI21SJjVzpvCA1xaKLtmSOwuLJw78CxC8qMrD3pV0Sk/WzQfOrLLZ+iWGfbNjUgMs+wHvEC4LBkV2"
    b"cUzlrNXdQ3c749zix+BLF3RbvIjfkIiKwEZv8PMWt18Ub4ApwuCMyFTskzrRKuRBxCDcq65fSv2mTxA3IdRLTSm/Fl43U48v"
    b"iX35Eei+0tvQ992Qw+ZJQxlgTlkJNGutMT+fglnGmjvLnRkIxOM+BDmUT6s5vEol/+8CFftC6a5f0HlFmmagj2yWaHwsjvHl"
    b"tXsOKnbL+HbUpUJeXf8FvL0SOpS2eVXDGxhYxuGOYZ5h7g88QlT+vaY/LYLPZk2fbCacdnnQ+u7toWTTAVV6GVD7eAQt9W11"
    b"yYyR6WLvEMJBhU5RvbmsZYQxVMfEOkYr7niGdnMYyRD0zI0xkIpd+1XrYCXdNoqBY7VKDBgAuGM5vLE6Q/BXNsXP4q37ad5/"
    b"lPG2Kf0TTJN6Jsy+oYY3RVl1lZw9vE9b9mIfc3kkFy280xRoWTBC44RWJergdO91p26JwWPOTT0nnxBjfhIFDqWEwQW2cizP"
    b"Gad62vlBMLWkhqO9F6t7J0n5xn3Xe0qe1BcQg0hiuznWOzkZvk8W3LoPkFa+T2XDs8MHDbn+zebMcSzdPilwVQiuwZpb15Gx"
    b"SgdZrKciL6Y7V3OXxCm9I1Wl+colq32UClO5eLF135xq3yDtTc5kiZyVJ4BS4z6MrArJ4bwB1rTWblmOcaSdQb+Q5mAEN1MO"
    b"x67omgwld+MJje7Av3VhwUXi9PN79xdTKc49Ye54lDTPHaFjWWL5TxCC67mW+tE255H8hDOTv0cUtby88TtxLYfVicMtG6G4"
    b"Eqa0VtKbmSooGvvzmPe5Whn5cf3UruW7HyLm6NKMfvsMa9cOlqsOk3FqgM1Wg4kdwvzl0J+2HxWwr8CcHSde07T9fQIaTfEZ"
    b"aGeM/HBPZcdB4XGg9MoC/oTbqjmTQCo8inztqOZHHWaYUSc8H5vDlFZIu6CES6DLVeGtm8A1tHyWRINtjUkg3zmazk/zv2c5"
    b"nuAnpbYUReUUO6sFXdI9mOHEZ1bp60POFRKp7ZC2m9j3YHtczaq+iBOjXF5qmYdc3hb36hI1ypEcQ2T6f8xNew2FPAjDZu9R"
    b"sEIEqVdbL+sPTyv7quTp4S1OXJIE8ugnE1kAGrbIhZXMmT1rMcUqqnAsK1ALeWo8pulxsqA9ApJ3pv6qY5T9dOoykwebLjCI"
    b"4KmulnV8aQyHomU+g8DEURLcagSAtfLMd5b1PkvT6mqqn5uduUaeUXbQTCcMBLuEZ7ojVWnQwwqmTcgUT2ccJpB9NbdXdIo6"
    b"GyRmZzlIKK4jw9PlmyVFH2ByOLn3SV2F5/WCnyUEYhnsdppstoTGk6s4K8p2DTzW6T2KtXhO/gKd0NcJ+mvQdOPlN+bULCb9"
    b"cwwdZGGpHl3lmTedpWbL31EFbCwxJjGEVQyGYbUklG6qq3yslBnty5+TlZWU8GjWyqNbPUz5UN6h+i3KRDwk/oPvftaNfAl+"
    b"PKzKahK6jpuUoeN7xUcrD1JMN5r/b7ANIUF+dwm9XLMdLTO4idGdsstx3ybBrnX1tz2bjS53Zxgh5rnnOsBoCBcNmgIXji+x"
    b"puorqY3HjbjEh/f8UEsQLkAuFuM3TbSJwGRKlGnou/yr0MsZPDNUhSKfVLzjil+gb8UfT960cGWBSPVv3gy3kzC+Lvrfd3WM"
    b"P4T7qYVtMq2NRuNEPi1Zi6VaBRsnaCi18T8euiHVZsuF1Ql1zOqOEgT2z9yW+fkD3jyjtvVlCT/Xg5RuWzRsoVEsYbqHJRZ4"
    b"4j5FLPSVGhvNoHQK7p2vsTxirX88g4qC5bym5M3+Rn6ts9dfI1QFKczKLj55JxM+G9VMo57eJfcw7vpjwp/P/Hw+TOeiNLGY"
    b"McrzG73iyIXhuohgvzw4bvzO5Jv98Vpf1iVbEp869cWKL6TkFLZAvykErPB+Ujh1CtTFlCon3KGwkxW6FdCzLgVGkUoBGj/4"
    b"5xuWP/vO6KJcH0yol/mFPs4ZNbeoYCmXdb5JnPFijKzu4XahPhl96JHDF54nhjuDIrFtFdwkF2dyakMCygoAxoJF75aRgmIb"
    b"boITaHWJi0aoGvHarIFGkWudAR4TUxmE+NFgSf3qhrqXplGOvHbyxVWArQxnnksK3oarRboJi0csVwJitmffXucAwnCBP1Ay"
    b"2uYPaseQ/fuMiP9ndFFvG6eS0h0fEgFVhJIuOVO6OedoVhjOuygM4RrfL5IZ070Y1bHMjaSW+YbyJp/4TkiDqCE15Pew2qmY"
    b"EqWJqWZpDr7so0xmCRyyLoN9IlryN6Cr+njbzdxKDRbaBV6gIkLsh0+QvplYCbtlfB+WZu2kW6dNCZV9CpjjDwo0M5ylHgv6"
    b"1gI+Ipx7qAvnAwvufTdAyitaiTmuf043kiIVnQDeg25okZvdS249zy42hQGLOtwyaxk4lUopkZgefw8DA6nz7HOgjF8IKtPa"
    b"054dgWvty7Uq0CJX20IMNG7TbgWyp93G4PN7F9wlFh14L1p5B2arI0iXfYY2lA1yuuz7SQPehHPHx02vkNDrBrroOaAOUpD6"
    b"tXB2IWWN9B+F2rasXf2lAFwr0HgyN8QO7FEFYJpIXALDIVhDV56v85AA9ArubJr+3X8g8gJuYi0INXEG8FrvSyy7ZXAeJ//C"
    b"OKf06aDsw9Ia3tM4oDGrz1N1Hmota9YNUnKcHM1bmrCfilxZLOCCaqapl0vFHlYxg8IqgktvsEHm+1ZBzojOa8zI9adn6DFA"
    b"+kDQ9qsBWp2VGU8EQH5LDdP3bSZUvjWeDjCXrH05QAk/gFc6dEHFc/jZpmCaxdFWC341CQIgdUaETS4ALEu5plUkHI16J1cG"
    b"68orQoehjfyQGDhKiAdUmYNJQeH0U6HANviLaDFMlwsVyJtTKErz4SW70yGrxpJjrm5STB9zz8jPYnThAO0sHVx2KUQtEeLi"
    b"30KpziVTSKC3yYIR7UT9sVNo35EF3A+MJZ8KFqnT4S1eDzfATZ4NUQnlKJslvh0+LIh7Z721tmT+veFlDboGAdBUXDlt9E4C"
    b"d3oq31TusK2b4tmHTZmFOPECqnr+6y6t5zCB9e0AiDhAZxZ0thuK7XTykw1MsF3aIcpRvODNLoXgy+m4hqlFxJmXiylHqy/n"
    b"pmeqM/ZygqV7Y+9u96zehdpk8jgW2djAeBwgDOUF2JSyZ0ezRG/kvwx79tLGg0tV4m3ghaXILIgz3eFxIcpkWsOgziOZBhlJ"
    b"QXJOzkn9VlvqpkmjjS3X0tT7oG9G4oneFp0+hwWJ+r1+bsrHJ1E//pMGKsoLWVidAU3ZpChFp8tuDoNGqci5F0A/d7pJltxY"
    b"9Z+jiD/fJ00E4XvZufVFNHxjZXDlv/i5QtdprrxAC/ZJawFygIzXn8NhaVogYl245iMmpis/fzD8fxb8pv1Ug247BeDZ9S7h"
    b"bbMvG8EL5BC+sf5YQK5TgbXJfL1RrzudFMlJNJD7fhz4v6NCdnovLJ8Zy1UKh3E6h70JnR0jUmhUM9Rk5YdtRyGsslCZZucy"
    b"/+fPlHwCfRV5q7ESrZSain2Lx+FQeiaEvuKXi3Nzz5PWbJPBFdY+YJ+rzFRYYxBFlOnVD6Xf/Zx+Vak+ub7nusHZ5swDYx4c"
    b"V7J+wiZKG/5Qv+H+2mMFQkpdiyyDDZm4UkH2QxAvzOrE/N580HxEb7LeE+OYQ2ontOWKiAhGN7K9D92OqWOFhRqnzR+dDJ5i"
    b"zu+wAQ9rJcBGwePN90PfrKj4PADfwgE4ODMCIcxO87OoSRHlDR3DRO/02c2lbG6/+OGTOSUyvOdjtnOn1WrfzS/VV0+0mV4E"
    b"EL9xsbe6a4ZejtOgP5NRf5q39bXlT+ZHYBoV6jndYQfGnlXHk35cBYgIqloACLPRpItkGseSt0qFilZDmTsOS30ap92ruEBd"
    b"Y0oWLifnXqUX7dQotUMs6mVf5mxeleXqqF2zvgT8UTDcrXoeLFb16WL8c81FlrqLLSkuloAg9Dl/nIRV/gBJ0m45p4Z4v0/j"
    b"EPELjotAX6XQWqy+55IcOb4fPXqwHiWTEHRGNwzaFackWFerVMKt/uGOUKsG8FKeRkwmzBBKbBAxuRLS4FlxIFMy+8hhmOus"
    b"pYW/uJlhxkpgx+o6LqsX7PXOTBlt/UsiWta7sT8eHk6OrdEPVb4VHmZ2RrSDAAqxMzs9UyUFDKqbh64qXu1avVSEDenKG/Qn"
    b"kTdJwZJtzGwAvl9XvF+hdljQPyNbxMORl3DJKvkGf+Zoj1GQaPDlEHFrd3w+C4DiZDmbLXvSHNXSugRu6QLS4gcfyvq2e+Op"
    b"gZwMZno+4Q8osiFSKa50p4pI4MkN3zU22W9O42s8wnUydoxuBSLTVX6BZDpze2ZgvlG552y+nZ+jKEXanxuY4FgrHW/jMjl3"
    b"KSFdRE5D9b46FEI2lMiQPtl5H9tMiliUzAMBv7AUM6Uh7WBp/MRdw/N0FizLmTgpz5drKW9aPmaBYuYnC4AUoaXHbB0rcOWm"
    b"LpZXx/4RQy+XF4ukMlGjgOSBPs/FadSZMOzqwx3Gd+suOP6N/POlSX1lyW/C41pRALoxn4q0JmINMWG5GLOob4yFSVsbFX3Z"
    b"iPbIFGue3lnxldvd85mcLaeLSiJB8tc5iGUjUxG6URh8vXMuWyFYra2old7KV5fl7+H28hyEZTWYDI8NaLQHIjgyBEmlsu7e"
    b"NHwUDhbGfW4BMNaeH19t+RCJNyOHDkdaPUH6Mb5C+o8qS/KyVYmsCiERYe6j8B43r4+7s9MYhSlBrOlnpBFj7QJLR5wGbkTJ"
    b"yjMWig/iB0T+u5B+8qagJrpe0UXyCuR2U8/B+4qR6SMFlXvYuI5y7IwcEXa/rU16r3jUpvzvRxUu8uD70DFchOddnmkEtb4V"
    b"/zyhzeF32FGBVLG/zrdbr+QKzCuQvz/jhtSfZXL5F1YxAtAHFL8dX92cJPiGqE4UPjla9EZL/6gGg6E1r12HuYnR0JwgqCw+"
    b"uuzc3C834BJX+AZZkphO0XbDAanItRlAIuwL9HgEAX2igl9kc0QYXLYF+XHBruGsf6PeNSVH2YLRiJ7i86uscEmyiP7WOrjl"
    b"vmW5TRcnYPw1esU9hhHTS7nMmSxMkGsfXxbNj7sQZqKpaZynQj3/ok347x2wMH2r1/jcZeAVz3CRT/i8qViM24dtGOmaGEzV"
    b"ZkswEBWT5+Hqa3DaW+MsQQRRTk5TL66IuxyJq2LjF4erzIYWrWHJoxX6K6VhUjby1aQ+rxYx7LEcNgRn1NH+U513MWAzTHlV"
    b"MMUNj5zM9eO64K8Av9/ZMj5PCn0kj6nZbOpR7ibtKoB+lc47SblthiOtiXWa+erqGYvlRGNVdXohGVgrEV2XP0Bta+0UDx4c"
    b"XfzvOzsdZdsfEF+riHy02CuPM0YLvH7FS9+3+kTQHp7lxNihPvP0Km+kKTBe3ZEAgdzLG4ueeN7MxTG03kj5+Do/oLYBKYFZ"
    b"0T45PBzit6Ecilf4cY24JyoyAWVXzff5MP4czDpymmS9ESenftJaMdM50eZGwETfznbnJk93QzFKSwoCPWPF9tGLUC47ZwUr"
    b"z/P5/A4+UdQNmWXroMvFsbU3veizuHvrZMGz7aRujmIMtbb/vqUSBMZF5bHzlyFwQm+oJs3t7Wp2gfh6ucTe6WVq9nrex4eS"
    b"lMO2nmtSWE0jCnvlqq8U9FotbsNcLFPTN7GiZcttx8QTO63HTcFj7jmzonY04gSSBFwK6yyIGKC1yMossc7IzHAtgpM52eeD"
    b"iqQyOrqaL6c09qwLvi7S+PCr+r/Tv8NK3f597SO4yIrD3/U7JvudplmHE7bpIXumKfGK/99nzpYDtSLgynHNeKBPotsWd713"
    b"S5yAgcC1F7DPvL6LTHYM550BUa09AL7GMDN2uxOAYhCrt4uiyYKfK5udVpVXUW7tlZepdma/kHEk0SjJc4fRJPgiSi60GZZG"
    b"zZJuslWtlB7nvAWHx9M9CELxXa6BJwAmKEgd6JGUE8pt81twF3ka8oGWlBkUZ0Qm9L63HUVcekHpGev9jxdfntu56banhvKl"
    b"Me8ht1zEoNK5PxxAMb7fZ1TIywceHlthO5IfcWnai9lNVOa9Ec0H6NA7IlJEcl/lNj7/LWjz2+mzCihHtfqgzBiFRye35dUT"
    b"1Le4FaVHSBjEwh5wF5dek99i6vvLXfvWld25oW8cDZ98xKvOeseUcx19xo3Nedx4B9yWCY7tcX++qQ9H3DXlGXTYr6rvASCK"
    b"BaSv9tzQLSiMxf0r0WpBRxXg12QY/5K2EzaIcRvYHJ7+pCakLPK0TSLi3uJL0MVvk5ocP9wey2YPvymIpQ36IQNmNyUP5M2/"
    b"yqwIHHEF1M2zyiuyTVgmuSjPphFk+UBg9aV5wTDNa0UIU8OJayld5aHe8uw++SRnf241rYHmY0EHoeEL5xgsBvCtZh5RT+vj"
    b"n6oxRI962LugSGT4615FdiFZSjiluEnfdJrFYEN/z/0ixMGf4LgjH41pevJOxAtSBBRHR9T4NZsRzIR7esknaR/gQNqKSgud"
    b"wREZc7EGuDv7WWuWQGJ96ZZx7lGsP+8ocKKkuSaoRkK/YIem2PWbbgsrlVuSRt+teedZ/kNwyC7O874CEtxP/iSBOcz1UfvM"
    b"k41SkjDnVb8uQWDbXjoq3TnM/PWTKIedC5CRxwrX27AvoR0vSphzw7AZhct6HqrIoOhevUGR23cgpc7lErAEdSY3zS7RybbL"
    b"mbTEiFhXaLv/7nPDiM+pXxEat86j7EuV6iI+blwocN7EEd3yF0BazrD5pYrC0/OI6gPcI8Vja9DblIociQXNowGSLiOALoRC"
    b"9Z1yvsVXmk/18f9mw5U7q0v00XI3Ab8cW5pSYlVZb3LRJBErF9HLPC7j1n4D1ioqviaqz1KnP75DgCLdmEfuP86aqRBzH5AI"
    b"VpOJWbek8jAgu7QJSl88cFjdSxV8ForbMxLDEwuh1Xw2HyPEMxTxOiI1mdavDe9noUN+U4sVrAC7BeITMlV6yRPcOTZcXXX+"
    b"EnfHSV/tyJPTIc1cKAkk2vlqS+xC7XrXSMTEJT/m8wwF9/B2pc1/auhOeL5x6LgIcvz2b0Wh4aKZ1lOc1ejoi2GGRMqP8KJS"
    b"be6dzg3GwCCJI2+VPX8mYBklXvKTMYp3bkAYF37ES2RZOvh/aq2/8Ssqk3nhfrkrFakhN+DqJLV+YzQqYrB8JJzU1HyBtbho"
    b"TyjZFRxgT0Sr1NTAV65MTfMG0uUqGglOYnyW/rv0GeGAn4IRWb6iGSWqwvy+XFmFmDao/zQm4icrLjwDEZBWBZMZSD1w9Sdm"
    b"WIoQZqXq3s9hSdub4o2lmufrvfl+mbBO5YobdTHgT8dV81u0ygXs3Jtz3mXblw70lySn/GUJCYwA4HvaUTQiIRy+jtzeIhZx"
    b"cYae5P5NnGhUI+6z7sHp4D3XlMCtLFxtsIkTpRpJ6eFe97Buz2TSzk0UX73QxCJFGh+rk8TOcuJH8/deKAd18pIVhex3n1vB"
    b"RAux4iR4LgVkWN73m5/1PP+2DuZiODW1m7OUjoIx4ZjtFELlGMJX7HUYhsSK/kLILOnkT24VzeFg8ATDIP16FZC/tkmssVD0"
    b"GQwhSzFvx+IGFceemswlWgmLj8m1SnRgkLlN72xoX6RLIEVlawTXv/Qp6Jgs5j2yjy1dPCBuq78F2flh8c5lr1EcP53i/sOV"
    b"aiC/o40sib9fEAv5svGZLRhgqjma/aGJZWt9B/biMeryK6EfYNPD0Mm49syWPHQE86D9EOeEI1LSB0jyBib/oOOSQAFmrJQC"
    b"EOpNgoBSeY7bGOrLjSGHrqrNIMblgrp3MASGWzC/l2IclpI4ZcL7IRS37gyScv3Vvv5jIBGegLMAUDwBu/fXWuX98D8DjosO"
    b"giK6qViQv/5hHeRs/bT1SOix0szwIEzl8diYhRF2ii4tEogNBGHCOfkdOrhISGnpoXTpjsj9eHf9qXVpvZMd/EpCbymNvaGx"
    b"eGNBMyTmk9YKLpaZyX/p8b90aTibsKDC46lz9fxLCSF9ETSB7/jePAaCYC5opl62+hCyyG402x6vnkUOt8Q3PvlPhmRSiZ/h"
    b"wdmyq4Z+E9Ijiyp28W3N/I7LeJikS4v/gPGDmhoEF34r+FcY9NLgBUvdln8Xkx1Zz6ABZDDDg2CqWlOoFld8xUOja//IuP0B"
    b"fh8Oqgx6VkeODIaKYlbczuTPOgd4nOjp4RNo0OuxPpD3C5T1VHflnPCMTro67jsI3ohrjmB122phgY/AMDTfdttqMTHVb5JJ"
    b"Z2iNxjVqTb3J/uzDiZ859U5i+FJIE3wNtCPBltX2z2L947Z8NsyZCv3S60xVq7nUf3S4b1pG6Yg4mA98u8siT7X1zfpnCBJb"
    b"7k7GVQe1gqAyNzgikXRHTUmBCVfDuy/n6c47093DnoDB0EZn2TJtw0js9zch2EiSyeMxf5XnGuyoz+gmnPIB87wAu70rpP6U"
    b"6JTRipxflc6ooeCZctRGwR6klrnCPLcvMQ8eBzLVn8+ErYgLNDMEXg7LR5GYoBZumr8GgJ+O5fr3I8ietna5tR6y0SNNilhX"
    b"YcnKnV/rGK8yKJSx7+X493zfA6flXrOwULUwcMdBLZQemfiP++dz1vXgYKIsIEdHRgla7lVcIYF1Rk5TEVtNtN/B0ADgOykh"
    b"EUPas/GgwtfUQaVLaRTkX2sxn7VwvPusboz6lIaoC6V0BXi1s9ZonrvrmdoDiTmkssw/iSqWpfOLNEHNbKSGlqLyL/o0rZTk"
    b"J3sutkbmbwgiHurGYqo7fx2r1EaN6zSl/1Dv7QMSVi12Ej1Xkq8kXPs4bDPPqdc0AfDYR78xnt11YE4k8Q1T1Mt9nqBPrkO2"
    b"1YYdvyELPbkF/468uH6hcMtHn+B2gy//iRS5K0lyFGaDiFh7tNDIDitMvd0IPH5bVSK0108VRrZOumr+UqdU2YNc47SH4gK6"
    b"Uj2vEWiYUnb2w6ikU1h6xx5OeEze8SYbj/z3iFQHfgtY5kYujN9HwdE+SGqYczVEsRTa7xDodjzpeAldeCXmNuBQnbbBLzSd"
    b"k/A3/mbwfe86RVA67/A0lBA1a6ZNen3UCAowyN5UXmCRMOQmfAjQc4zMBwUmf3Z0c+8j4A/By/ofuVPZ0ugcPpyks+NYG/Pk"
    b"wqYRVHc4e2LM2puRSzNEz7PLbA8D8zlaMeWogHtjGVoRmyZaP+KYoUBKzQGFAU3nTyGIxdX8JEuoEz3IMUFQYzRep4lVjM+C"
    b"NnX+z2IL9v0hLDMTvv18iRHmD6ChJ4dYLgkmHrnJv60bRzNjG5EWf572h0kOG34EvMu+cO55AOFIpt5oHY5lMl42/Jb1shJG"
    b"XIFtHDZuyILbieS73hybce+Gk7nAxZkNrpwl99Tx8tdDJCVnV9FQk5olZ0Fw0ETCyNEDh47MiFdx5xdQ9IYoexdBA5cBqbJS"
    b"Lkx4Dq3VSJqMsu5A0CQtDac7ltK/2vFfC5WFsmW0nzw+SEy9h9bn6+Bg7osk8He/qHd3S+CVHNNmcqf10rQ340ceXCakXIiz"
    b"MSm67FYySEkKw+8yenbvL6UOhKpniq96lSxRxGZV3qVXhIdHY5enQFo6qyH115s+Bd+ArHNiwd1TsQ97b0NUdQz70rBrcnlj"
    b"6XDeT6xGJMPUUXhSC+PdqAw6zpHN0lOKvqUgKRQj6SnChRQP1WRff2O8snEO9QGz9II6We25GS0HPMt1PnC40NCEdLDPN3wo"
    b"vHtTQIoO2KqTJpRqhsoxYW0wYpiaGPCa7I8665H0EPSH/qzyIwRD+DQfOSXfWfbuiUFUxB1mYtLIlrlCwJPTE9cH4+LCp4gw"
    b"eCea6bvh9+kkd9xVc/oS7eolrTk/W+6PtC2YffM6vlSthhrGFvhHNT2ocVX9kipZYg3cxoCpvq9r0ZyR/B6t0LVDJnYUVcY7"
    b"das63uCcnaJHeFOTYgP3YX1g/PPJPkWN5raCcOKgovIJiorQS/SdqasAuoHAQ0EL+ldSU3BaSk++lm505nuUF5XOYh5vT5Vx"
    b"JyLwDyXHt5JMBIt9yh19qryXqWsbDO0gGXEvrpaYceHKd1lBP7I1ztxJhrshJg7mc6XlqNPn8RCQsslZsCPcI4/BN6i4JsVo"
    b"9MzzKHbStkdiQiDXHLMMe8H5a/ZwPlO4GIKvOkDAZRRRGDNnn4VW2a5lBFQvyJnQrga37/TFl4VwwvG1fCjQZkwg7FugI/z7"
    b"5tABzpCcCOdpFfIuRZhcMUaG9CPyZhV1k332V+0JWNPtu+/zPm8dHaR6kefEhXn9nspqyUIztvwZ6HfhfokJuzLO6dWY3c6w"
    b"bDD2y7s3wZmh51I4FWKT1ihcPYqC5oXrkCIjnPm+XIzSIBCH6bjYGJ1RDswxb7li5sK23cLgHkl9SPV/REU/6JqSOaW77mg8"
    b"IWFJY2szriHceWJfwWIBgba6fPac1rt2jWkWat+58GHdn9ET1QDygd7jNKRmzdBxiiSGGzZ1V4+petxVC8M+N4KMv7+LEjR8"
    b"EVdJc5PfHhan0dn5p+g1Ua5o01LVGCRQpXrql4AXu4xrV3pk/S9y+jqDE70Y48fdr7N8WHAVjUx/WXhRIlQ5dz3CDKNoEm4F"
    b"de02EGrFJtw/NeKLtzyWXhxukPM4YrOoARvLmmeqWjxcRMKtto3eeA6noALKZ1tsfQDoLSgwTuSmjbpaqUVXjy7BrTMpOgbH"
    b"/eQFFc3ek3H6Pih+eRRJmz60QQFrp8a8ysCszX6hTQf1jGPdvdvuw/gHch+iKaZErAjhGJQejqDX3ozWrlikumOGCqlX0osP"
    b"a4wxFiOCpvtJEMhQsEJYNwTwTA6HAioLjyBqT5/YRqEjSomGGolbyxqDd8C9jkOTk12ET18tbibnlOBFbtbU1BvG/F0E8Mx9"
    b"LxpDaUlIFZuFk0OUmmz9FrTAn9bioTxqUzDu9U+uci75xILEbVq2R5TikYPLDgYiaC5sP2UVam4LPSxHphmKmIhmeOukfacF"
    b"0EcipLo/RjqJkq/A5txle0H9rezbj8ceKaJu+53cVLzCHpGZmyC8xfOSqsLyxo7wrG99KBc/f0megrm59YYpJ42TD9lMjfpF"
    b"vyx4XXbbvjuhtbLdH8phy0DtpNeL4l8qeMR8SpgLb+stT3wPwOBquN+qpHg1wOnDgxhQW6sgbm4s7woxyjkWoxCbviquSwRD"
    b"V4oRnFxHqFY5Gvk/h6UmPOiteK7kWd4lqKhb6HEXxpQ6kevm7XohsWStJe8Vk0Bovw0maFHpUDfWFvxljgddjcawLRY86Ek3"
    b"iWuet/Zdmq3mi2hnM/PcGAjOegnjV/lXgkgRbCcglmFALlcfEEVeRMs+fSh3+f1whC7eiRv9nJC1cNjuJKnSfY2bkmmnLcQP"
    b"qF73lpCHOwmlBT2RTWYFFbizbdFgJWc9C9+wR+UyG/O29pWVS2pjFkLDUxoHerburhHFeroZ9iXA5HcxcrzskosfEx/x+thR"
    b"wShsJi7z5xo0cdiCf0WQMczBvNOE4KPBeeQqT8Ip/UdsamTP1doVrPaBL5ndRPT77ZZDBIAbqHJyZXPkatuUqhiO+nGWgzRZ"
    b"SZsgPChUZw7ORaNm6df62tsIq6ZTmv76V5ayZdKxS0HEeHwzH7IJn8w035HsWeSpm0+6+z56IpsCrlw+dT6+dn8pmMBfxu8R"
    b"vXC6CPQa2RVtqqhtxqXylZ4y8yOVRudeMjaRanFveUapJCo3Oe5mO2aQg5mBG7yTB432rvmlUVWeQKWlto+XsxHToTKONY3h"
    b"mfoI7IFSGreEt1+6+q2tHxILgigMMFM2m2TE8153IJUuNmbTFvbLPdm34CPzcBmyaa9Y3sJm+QkppEfbiNNGh0EvcR4PC3hi"
    b"24nchnQJNWEq/zS7lMkGdKaB0Fv7UdLPIbai3fU4QNqOfvGU1Y+dgzecCMKbuK9KdF82YfsMXajzEyalQOrZbDuFacS4cHte"
    b"ZKM198jkHBAF5TrEa32nXw5vK5HuBIWiF2RS8WssP6a9STf0OcLG4GWb89XPSNeCc5INDzEaQcJnf7zDrA/jaBocS1YhZh2H"
    b"vRHi7GUBOZXmADT4R0Mx187Joo7/qrTw46XbRdug8fDVV03DgX7w6PZA3mL+8HY7unNc2Q029u4ZZw5yUZtBZF+FT5952eo6"
    b"4GzilkwOtQmN/HZQNLCIuNDjMQgfcP9ExDoBkRBt+Na+Rqdy9HEaaqOzS5PY/mN5n7WEgGTJdaTA+TTcSdU7xZei2CrqIlgF"
    b"v/L/04Qqz/eoZnFDB0ZY/dm95to6lj4p3TDetzyUZIYS/nZPxsdd5wisS+qzDiEYeasd2lDZuT05S9fMyREGpB6MmKW8QeLd"
    b"9OP98spptUyQulpCRNLFHuzehVLLyKUsvEmtLd/v4ee+HylTdqEY/ASceH5IQ1bFcpfJ0QqZWJ2FWGLsMe3a3DiH6/O/9p9R"
    b"d+eoRRXm9sRMDKaNja4JQAtMUetWyJ0clsg+TFHfd9XJOJmNr66Maaqp0tDZvIlrQySscFmVz9iS2iGFHinUqFcLLAlBvjnp"
    b"8e5s4L2G8AGGGRPd3Omr0eI9b70gNwPuFdSs2XAe+1dUWJsQHsIa7A7/g+NhQFP31zGR/GFAC/sDl0nIz89BJjc/AksNSUhB"
    b"40c2+py6o0DrxeLRP9/m7PhKwCbY4wEgQl5hJLPsumeez2vR2z+F5k20ew7bHhaL1K5JPjlcahZtY24KksGiC7vOHn5JDk9Z"
    b"uDMNRR5njbRREJauMB9OMyiMFpOKMVBbApL2mNLu99F074EBG7ZTo9dlTMfcheQxzDVauwrMyHj6PKhdJUpg6nRkzKgEdxEV"
    b"nqmctDfry1KwaIBXQ/axetvMeNVQ/LCQJQqbkmR2umDLwhUoYqA4t7fwZhz70O9dDVb4EJIfZ+Tco1JB6ivKUPlxfMe1Uauy"
    b"PdINvD+hcet+xXdMcX3f6AFrpWWgmhZ85J+Vl7wIN+2jDrx3zmtNtG7fZLX4z+tGZUcbTzcFwqXEj9PGAEgEg5CpOY7Xhq67"
    b"yS4O/BuTEMpIdwN8Za2BCkoMeBmvrtJRv7QwdRiFDl35wfjpJNIzR4ZjHTkdYopICKdQyemEGXTCxusmL+x1xiuAg788SKjf"
    b"mnMaqDbwLL9uKxmLr4qvy2GQ1/t+Om5ZiFMEcwVRCtT+E8vFX/iSziJR3zkgN5d0WRKMFNGxPATpJrRmxRifGX5Ur35XkPhR"
    b"akeyZasA7X8bZchEzCDhRj2fpnDv4tOqVEJPDSW/le3MEGwcBfUuNNhfmbZSdYBGDorP2B0wb5zC9S+kI9tZs/6Uz47AW4ps"
    b"lweOmMLNziNeZzh8OF4XTd6svUgukwurAo40KdAYG5daJiqhXHBCTMDZqh2juQxNVytfVC+dexYrt0u1W9IXec9HYRPs7Jzn"
    b"XXs/WvvO8aGpU83WUnj6K6rn6lkshynE+1E9CcxfoMVU5WIVzXyqvxhN1eaC1ywJ9iHksx3Hmp+ChtWWxnyZ2YIDJPfw7Eqg"
    b"X6G2XmfIXKfCyt9N+yyIEZEXzDCuF8FAiNB2SWU++rpJ8DfpY36dync90EvAAQVm0smUvTkiqvzr7AdcZXxzx3mmWkWz9PyM"
    b"m75HR4c2PYC47slFK+IXgSDYhcK7FEdl+FPYX7WE/KxUwVP0mcW/ti2S2IYiS+n3RTJG0JuoKOodUSnbkEvQ9yljPYmxq+Bq"
    b"7kKgrE2/zkOrJcPKExMJXN1g5B1J/cv+hHiDc73TkdBeatvLXHlytbLpDujZSoFuxYceaql7sXCu+8FQUhjtYlznkOnkl9Ck"
    b"GNEynFnL+i3SioGGMkRoMf/GVHyI71njCRcCtS4RIe7oXahZw8mAmnCASFAOHUMUaZbp3zRKCDvgZojvwP3UddwPaqoYfUet"
    b"ycNEQ0MLC5Pq/19pbGg50Smnh65NLMcuCMsgLPWZVgQPv/fWeNTaeODl/dmjbQTyHTaHwcJSn7q0pjnms1fnCM8uHXlTGAbA"
    b"cz3MpTkFB7KlaAb1grA3I532y1bQXRZV9LG0Wni6EeoOwHvmqDtmpEoc+DIyR4ZaeBke1ahuZRVO67zb0PLOnju1RMcNq9Z+"
    b"5IENITHGMreEfq5iTEGF/O49t9YudbyUtp39ciHF1HIz80VCfm34xydO1wXtVfwIW5LYYOoZ5Ma/8m/My8fiJj2C8U5Hsck4"
    b"s/NscECNO7MAO/hyeFhpZPGvAAoGCgKMUP00EAIhqyU0pESxEEmjqTEdJPcslpy9QhpqltdaGC+Srg70mvtQFocmghOqrvir"
    b"ac4Zn5dvMPtaAikjhjbcA32fmlt3woAjv6m07wFggAVRaQNBO/cIQGLFgTYC121/bdojW9OW3Y6swsVpToSCNXByBMdx39U4"
    b"B01U739KpZ2iRWkl5c/ky0tTeNBLZn4PdSY/b38Ff+0CJiHlIBh5bY2MuI61tgbUaGURltthGoY90yayoZR0COzcYtYB8sgT"
    b"cyBa7vbSBZPFKnanljEGynYgRdvyxinMRgcKAR1Ebl3aPzMAPyIxiT8EAVK1GHDzneVg32pL9gaWWRfh6ThCLgvElptMjcKh"
    b"RpCmeNKEp9FJ/s0smqU4v92/vw/sZPJPFwNkjHIQy3RADxDvRnDfeAb8+eFUgXza4i4ZB/DrHwsKqARxPNbqCnmEaJKfATn1"
    b"Ed2vy6P3uVqC2NijylAGp3pANJmqOSZF5n33sZsTzfh50RA8M+F6toN65MFrxJQq+r4cK8z4O+bYkZbyW6WnPWIsAizBhmAW"
    b"a371TPWBYGW0Ox8s8TgowBfdy0qb0nVGZojBOxjqtttOeI69RgKWm/5+oydwVy0C6p+uM83kbHMurXBt2CKoKEMdidEnXvUq"
    b"86AEooyW8ncMn8axYSAkjH5dFlV3RN5X2iv/7FhfYzwa7rYeAErS9ZGI1kTlFsc7r2msoYksgiUYNxq5hywvu3SaA9hsxFef"
    b"PkDIU8HLWwXKwyZxIELsYOURg/MJk4HfLXMbYiwqe7DMEtLqqJ3YAwVysdQCFo7szE8Wznhws52pfmxAf50dOn01ZJ1qO+Ns"
    b"BS+DuJh7yh/n9YydQhAKG/+RApRNOpr+uV4W6Nmjgs1TPA9g/iq6Bj1xYWMccFFAVVfPgh9Yt1l+qrd6aB1MnFVuzbs2hAQD"
    b"pyzIWchalGGodWaHLTwab7ED24SjHlpTeBzlLHrwjmVNZGc61CYdP3ekygeiAo3LZ5OCx2od+CvqL9Y0pBKYFgNBVaT67QPG"
    b"E5q7lfnxQb6SQBJ51ScSyhBNFkpSrEWw2a9HUEFrQzZxBV52db42YYXiKB2YTbQ6IAlsV4ePR34fR9YehEVDFbRC1ADYpH8w"
    b"oGYwdK8K4MqLTh5PE1WRnjaQj1PZ+GVshlWXKlu0ujhz0bndypIs65tE7Gn8VuDnWzv6dQuCs99hGy++liwYY3HmzHIdpGwv"
    b"xHx1jBeQsxlwx4WHfWGl6buUI7Dj/idxzMc1m72251SkVV/9+i23Kd21tecsJB+DW7CDON+RiBuT3Ci2gg1ncDZXoNNLxK39"
    b"KnjtfPMX3r1Ds5N9wpSPSfCjsUHt2ZZqWCViZfFmf8GuvASYx9h0u167DR08p02B0vkN4pFRvkyxuzzEb5YwJ8yfdj4H9fNn"
    b"Ow476knhuezDOJ8+VvTKtOItQEnaYiLlzb0eX50wrFx/uwiZnQxNl5R2MmtZyJswLvSaoodIvVvv3QmwlT9wWny5AyWHoG7D"
    b"qwcAzZWv6w6RhDh4P4oD2ooOXd1qKqHIEkCSE13FO3TNPJNrXtTlv9UAxLCXL+cLV1rqFZA26szvX4FpuitCTF1pEbntthgq"
    b"YJPhZZAzfxau4Z1sUvLVFQz+iHIjE19r+XdOiBx5PbRsrVKPE9CFdk5xK9he8Oul0MURYJre3bz0B7LKqWK18zqHXjCMITNO"
    b"EMFFpVyuGXog81i9PC+Zw42iIDuioZ4O9MhpYjQ3OrRWWRu99cJzcTdPqKlgnSXONh+Rl7AQ9gJ00xr7rNWYL65rDBoZaIoZ"
    b"NGagKfbrQ9RizWz+EwE3iZL3sF1FJVS8UegZ1XcrVryAW8a7yl3cGKKEV35WGbFc93jSOxnkZh5RXvuESDYhuF0XB1aRwgPU"
    b"q39ggCdmBUgq+Q93jAxZ/R+BH15LfAm34DDcaYSMNe3w84UB0pXq0pFPILfUOYL3Qv0O4dmKlRVsdTB3Hd3XJW7vS4Zb6pcY"
    b"tjxXhhFdHmHiW0WkSImjZcHYYjCfCnMFIIbQheJ+z7P8OrxbaUYaYp2HZo4PwZX3Nv7aUJhEv+//uCfVLUk2LD0HwpZ3+hzM"
    b"KFtGvRc6g4FekkCy+b35nkhng20dks5EP07PQSHNei/CziWuoTFOxMfIXvXj2l/P6c0ebu/H0YBpMZpr0dGPWMLFnQESoqE+"
    b"/kTNyE3rPbv22YQsvoHfgRa2ZT+qNmtVtWJrDTB8+rk1IzyoWQlME0EPSmx6wgZj6UNoXogMkXJDT8eg28wzZY0qka0AW3x/"
    b"XS5wbCzkCnGX0USVnRI3LSYvewyLvKrOeABoykFWe4yOmnGd+dZkc5keWaaIj5cdZwAQLN5dK+aCW2v9EB240XUfH/5Q4GxW"
    b"fQEdyFHG7NM6q/NbTuzCb9ScGrLth8DIBU0qTGRUGom7kTaIh5TvGzy6jQ40KOinyIxaYNEw3ejyutzeB5HkQB/+iQrnD9fE"
    b"ZkPATtIjBfpkfVEbYaXD9iN6xGVgRyxf70O14sglofA3bHk5PDG3SnjhfrUTMSrv/Zlo5C9fzv24rbt69vFnEyW2dbReIvl4"
    b"ut03Xttg4VKfl53D4akJC4A75UhaLsDCa/y7a/AHZw/v5nIUHupO4NSy2aw8scB36tsMrKhWdQZ3AQlJZYam84esdPwS7fpi"
    b"9ObHnAmS9pazN0FlWQv6sMnOMbyFe+rpHat7V9uoyTnD9J21qYsOypVg8qa5SEiy8YhlcgHnIY95r/Q7O9cZ8H7AXC9nk8ao"
    b"hig3v21nB84E/VJRB673IOmU2V5FywfqsDx/DzrOrC5NdbMPJ4JLuFb5F8TVkDolWOXrWUBOe7KsMDlNjF4jILorIkgpjhhp"
    b"/+eG26ScRQXfyXZgq+PaFbhRSOaa2PResKfUT2XMm//jM3p8uwqjpzes+zLuthvYQQ4PACfdoj8HKGwYFUvi/2awHyWJ6JCZ"
    b"2SzX2sgvvdd9bpmlJajaXrfXE0V+QEPRUUpq3XyC/IM5oe84w25jdCTz8XHKGIQOhxLNeMcFF/vTjrZ8/ralgdtW/4NFuv6a"
    b"zNg5MkO0OHHZ8euLuMFRdEQxuMQ3gkaUGxcPFvUhiw6/AALaxNEk4kdLtQPh1xdBbImZV1zjFgN2B/OZadYroorImm0PhxlP"
    b"HtA84bWfiC2fz14VWUnRxJ4A8LjW6+hQuzTAyDJeC5oUzxZ1gFK/8xGLIAJS4mbqFmk4Z+rjKWSKK/3qgAmLcnRgVWLNtOU5"
    b"7b6IyWpROKfPjI0hqS29ho/Nu4BvKprGi58WrNagLifrnUfX1giisq5mDFEzWSAGlJYMJMn052Do7k4mnRDawD61AHjgz0CP"
    b"LsHfqeeyQKcqvwkYWR0NADq9Xgynji6QmMKKUJpXiVgez++DPjPYZR1PK/zfBbBKSmkKN6vjEidxxfJx2BMroeLT1q3ks5B3"
    b"gcwDbcA9cemSwenZWx9BeUXawoi7RoSXNz3VV1FLNNKN9o5qsF9yyPkFIP9fEe3W6DKoKh9/S/pPtg4++Qr5I8wKw/yhr56d"
    b"Ll94noc2NiuaFzTEw5d4No/aQ+W0L6oJTmiB6I1Lra6tBxSGLliLgK33o3GWuCBoXY70PgjoflY6ltsmbiLcWEiBRDPy3UH3"
    b"iDgC/RqL/8LDHSF/u74g8BlcACeMI19ECsgcNwhYzNDaaD+3Y3VS1Q473KRPK6dK74EvhMPe7jP1jPO3dhGLHfuejON3HntS"
    b"HnNCquyF6yQ84Y2EB1WcZW2KZwvqSVcyk9AmJnBVd81B9fjlZKwRCEzhOxwWZsYJwIQ/n5v5oFM9tBUiS1n+LmWU8RMTRdyE"
    b"vaXL0tGAxPSf0ILZhoLcbH6nbDiOYGdVag+eget9h3eXUpSl+CJ2bfErn8ZkNsWcgTo4hjFJ6WE72buHJQma/ZZJC6bevDAq"
    b"yUX6BN6PGE9/LqQ8pEa6YdL9QBZbdyjzB62XzI+mNN/xg5NWFSsDORgDxv4dp8JnXjFIC8oMjWDQuTSQuSODBGIitL10c71r"
    b"T5/JbSwk9PrJGcz6gtN1qLZEkZIodP3OTfO2Z3sLmxWZSUyMTquTZBvwXzvb3QFXcOyyhLz7rJXA4cVNRRVSSb0y6Q3ujWPS"
    b"ac6yNoc2mxqY93Fhay5Pm7SbBGUbRLhdNaVMoX2tWYor+7T74RAQN4SA9OeLMS956BWfrilPRsryO+Gz5fFKAV03AnCON749"
    b"Ku+jcQ7RBHIdQD3/Fe0ofMPp08T38giW8qUrzbRQUkPL8+iLmEWmi1SHpQEZLqr7FJkhZCt2a/xY3OCJh+LOuUwKsS4zT2Nw"
    b"Gf47IfD4qus9ewC29NcGVxWeu0T4vAiMxeEBTQEsGjnqkV4vzf9Q2ceT0BHFzUySKaIjUVwuifXzQzgzb603PtK1v2fYF1vl"
    b"Md436ZCM6F0jUjWTdikucPi+FMYsYKwNgk9aavbi1dQlBBl9NqkRP37xRqiKIjnyQ2m4bB0RRHjhleAET21MtspVPyxgbLcR"
    b"BOoM6Jkh3Y5O+inZGgbscnq3jYHeLOjugtVxoi7aEK4pSBR6YIISPw0Uc5WWzaoVYPNWYnmtxCZkeNfbO0nr/cMNlr8XtXiJ"
    b"zR1/sxjwxhvhIuTUR8FtQtz+uyDoGtJRi+f+6Wixm/wvEidmq3wQNVqBctrjZhKEmd5n5u+jzhsN6D03RMIzvYt4CqWRl5GW"
    b"Zf1r7v1Hj3ufJGjd6F+Dfx2RcgmIPsmwVYjDBerTIURSxevBSdGfNsAL4ePbvjBEdMn+K8QmJibFwEQsnZmXCQFReXKH3a3I"
    b"rKnrVwsdJXpADzcUqsOPWo8JpgCLBPtockYDsH+nKiKVZRzgmIdm/0RPLcbkuaL3tDeCfJgZGPoNUDtX5rYZWmaC/qjZ3HFq"
    b"DpwOHyD2v64Ggip6FtfhtH5ev+WdiqWdvdebTSihuXfvqlciAJg40ifhxwDEOF439cHDqwtVehxii6aMU9Pb2TaQ4kOthwjs"
    b"+UzxBe8OAc647a6ZCzPfrlmg++hgGGZJTRT6pBfGfRXTcd+NeVbPgk89n26XTZ4RTWco6yV5sAe49MSteSWmeVZMQIEPv6VA"
    b"B+cBY4Ow4WpCooeYJmXQnEwR0JXxXdrf0fFOlcu+CFMPVcp0sW3+DVt+AnCMDOQAb5ZoRcoEel+8VBzxU7e7X92Ax1nAi9xL"
    b"7eXvvH1eVXk3fwmui9XiMjdwz6MIR46/m1aQu0MVnouNlCiYXALSiZlAjerOSpi/O7L6gZdPUufFz3DOuZra35A3+tfxrd3/"
    b"CzsWBfs3+Mn4EA/meZrkrOu1WmsQJXV1mzPp2VxTsfB3Zsg1vTTZIut1dYIwP/H3wJ2IZMiyjrvW2LP148NNMBy54fkzY1Jd"
    b"C5iHUBCgtNWcLTHIWYqPCTBnTQVgtm5E40TrZz57pa5SkUm4eXITc6UK6F55FWszvfSw5AGVGY2YSST3Q6/GaVKVjMzBnJmV"
    b"9k8QrevuYDpN823VUaXvFE7M75xixR0jRc4hh6JjcAzx7ObqAx8aTgFg5GfChLTJCE7nyV6JkBuHJ5ZhIZUpcX2RIVvC6Qvv"
    b"BB6Yh7GytCdWV74gasjslId4zz1GxQ6cIXdLT9/JYgHBPYvCjDmzBUjZQkw3h7H0yASqK4inJ/wyyOhrFy6KK4DvrOOJqRU8"
    b"/lYXhDyDam9fLxU8fBTOTSRataTNY8BWFG1nfhyEEgw/Xcc0FuDEq3uP9gAXoxOW1Ihz5+6jc7Oz89ykfA4FFWQCqFIYTrhe"
    b"8E3d6jdmDkp44jSPdCKT64Iu15hi/7uwO7twB8dAc2LQHe+s4D6iBb9OCgr/Hf/Cdaefwl8/pUADH4bybgBWsGaXrkGY66SW"
    b"4bla7NgE+hd4M7FtjRxNQgiHRD3L0rk141P0TpLOj5WWOdHbChJ3CJbCdjbGLeejnFbKa3FiTtQkEkArhi+RZQgwuqcvQnKA"
    b"InEr7Ky4ElVwoL4MOKRRJ8G91cVhaYenfUl2gskp3vy2V3i4lVYNMeqyGFWyDfz1oFuLS+AwkVeylLshltTVeJlz8Nq/WhTE"
    b"ld50HfXeZENyzETJoPoULl1Vx+84gD+gVzBFayG1epVCKqWp4mKTdOWo2CFKLS2LvipkS7QLSswE5bW4IsBbYI93ZrYde0Kq"
    b"5ehUsWBS+AOejps5CrRQiGKyZPPMF8aRnMTppOVReQM4er+782InElXrcQCrghxwlqil+ks9ZYs3y2z2N+GUsgOrsm17UNHZ"
    b"UyclXMofo2eh90KMlicsZCV4AnK7Z3vMZRvY0DDjPdFuT0bPOVBsfmKyrVvsazeC/juu2qxxBFcpGVJTp9i2+oxErvnOOXdu"
    b"RkTDdWJk1koumtyiVj5wVQOjpTQlXoFWt4kXh6afz5ERkGWG7jp95KY3QBi82st1i0ru+Xc/1foPVxByy9VNSLOGPL12YMwP"
    b"TTmodfrk/QfT71j9AdCMkBjtZvhTZn07FfH0x3FDiJWQoMsLMxlT9oOHGoIl62fgofDZ+kTVIc8kpq0fgsS4VtyUAaPDzh8u"
    b"YYN91wC5swfO1KNIP1LbCB1JfqZtUdgjFhxeYSRgLkB0riz+3dVT0lyvTXjHkw33eeXCpilG6qVxu+sKv1Lht0nTZnpDMfR5"
    b"MvQhNesAr3qykU2Gq2YxBCXeFJqmpfHfsG8dNmdoCf1UVY9N5T5Z7TRRpbL0c3+W+93ajrmAmFYHWqkhkKeZ2vOUAjCT3ji0"
    b"S9iLg55Wl9D/Qu8TusF88o95VtQR7FJ/RLxTpgU3wkvPriQZlSlL4AQ7S+Boyl/piv7AtrvwwCrMnldqWm3KtoAgBUTv7OB9"
    b"Q45Flmvrm+N7Z2WGmUP7O4v1EJcTd5ljJZoxUVHAz770TqjafiK1Ivbvasfzz/+CV2RFn2m+QnzMc1jXhQzOgZxrO9QIKzsT"
    b"XU+pC307JHrtsXc3aW98dq351wx3tAw77rLKc6QDLG0/Yy5PDS1ZBDeeg+IUjAz4JCPjj6Fi4jYk9nvh0/gUbj0HFB/cLJbd"
    b"9/r9iGnc+6cwAI/KlqVx82GoZFOEg78TkesCgfk7pEE8ZUS3VR5qh4lD0dOCZ7hhh6oDXlpANpmfXPdTFpk/LnNF3Q5N0D3e"
    b"08GTgbylioaPIzKqwR5vPlR1uq62YrvveLzGUe0GO+a6Z9w/7Z9cXvSjFU8jHnZhBVxPhp/ASxUnQu3r5cFR3K4EUaafIIx/"
    b"nEkmiiG97x4M25Ifd1eDevxFAdN2t+Q49h/BDDqWlFUX9WB9swc6S3BRTGHxuQdLFW17wUDogDHjw7goJLaeZeqkFOwl+YSH"
    b"vviJ2imaP2mpSrk0L9CkndVlDkvGxQRSohNpCE4wFk2BKxslUpYXEMk1BTkE4zDWI+EMPqwnViwb6RUpAn4aADIU7rV397wG"
    b"lRy5kKePvRUngmtY/dDJeB4+VdrHmhKvaMk23ODAGHkkeHm1WM5QIjLFHxK8UVnxZNwGWrr887y1CmoqUsYSpFtih0gr0Ukq"
    b"z5GxEUp/6kOPaTf7UvlaLdZ1/2YPWFErLNHukGdvhBd4mLPSPCcdEFToShK4uuldFv++9eOTk18g2cE+NZTY7A7kyiqU1iEE"
    b"J2bibHxqdiQqRtX+08sg2+FZ7HPYa8a+PgwaSD31FT5kvGXEgPEt3vZMKeCr4KxKv5pR++XB2MIIJgNTjo/GR4ci8fljUBS5"
    b"WeEniSlaC3/5e5mEu3FS6696lR0wgpi6FH/8rB7SZdWLULPqZSfKC1vNwcitiYHVgVx9mSMr/T7YyNq0QbRDUZV1OOVrbvXS"
    b"mKGovx+Xk/+ABaXbkpXXXQEHUBmT3/nJnE6GO5F40GGrW14cgHYH7Z3C3OHVl2Shy78QiT+g1iTxf0Ecf0XAmYrtToT4KJJu"
    b"gzsdRhNJlfcnewwOO3T7mQDjaH/1BRX4/3r1PpL1+ycPaUJ5QP1tQeFsyx7dKka4LzOZtUGzb8Xt6Ihq8C35A0HFqZAQ5j59"
    b"Frvdlwzb0ihpuiA2WkK5xbhDMW5y9lvCYCbhFqHUojjq7JsZXqn8nPfzINmLw7LyyyHecuR9DSo1qrNE6rp8elGf3JnOy9fm"
    b"IX1qlTdXB9yI7VKkWWzfYvv9rqFnYRnEFumXbloMJMhq3BrVpZaNszczpcuo82yBinFUae9a+P4LiPnAp9qBkNhWabYW/H4a"
    b"04sj7CmMjAvkRKTPduZ+zxzWjqcaf12KroUM4dZCV0Ch9CKntNKaTWIvlLAVT13PxhRRo6nCBzae9BoF2GlJ+Dfmgtag/Iu3"
    b"WeiAUNOimt4b6J1OcG9OjkJojiBsV5Hpr5/JurN/Z4Icz/iCDgBIes7FvF4cz/9hNBbrRy6ZBwkwpsimlcLk8rjZAmdWYoS/"
    b"/DxV6QlEnbvjNJ5/JnxV/aiE84Xn7HoDP0z86ztJnx2v+EVVb7vr9XqrBm6OIa4IkSwezFskmOc87yjVE70LLzJN+i8CFj6x"
    b"zsCoAiXBMZ3xbmwn7yc1+mgLXPdBL/FVwBJMbjwgBiUU9EsKtwgyNpXb4os9E8ZC2aBWtih7SaJkYRM2UilPYQVDmUG02gKH"
    b"3UEXBni3zQHh7kjBonsocSZubNpaVVhG+B1JEM6nSEnl779TJ7b0KBiGAXw7MR0AVUaeQk4XILlE4uivNu0dHLJXwJ+PZ0Rt"
    b"iuGqnGoGqaQrqskk/bCZXIVy0pdjRRdkEaterR/DyXa7vNHzCDVlpxax/hUIGiJLtnCNGn2Ckd3jj6cKEPWffyx/rFF0FVJY"
    b"KnoaKNDcW+TmMSvw2K+bps7s6Dy0uvXmMSLqcYPLnJK/oF809BFykg5btG/M6JZTwhs4ViN9GHsKGA/A4wVWebIimAwAdb0w"
    b"d6jkRyHLa41h9TDEUEmPg19Uztt3LAHtyNSz8FU+An4/9YAPuyvvneWfB2b0WI2+twzhV0uXLEZvaQwXf4qb5TxYZrFKdP7e"
    b"Mia0ZuyNwJfAW5G2hdV8UPjHBUN+SByak6kZn96e4ZjATrmuncZf/ZzZ2AXC5HtbUeSTURejXYDSCOtgTSRd2u5NbOTjg1Nf"
    b"sgF4l4fnPc0RoJ8GgCxamHAyr3INzv63zGgs9rV1rxjCkMgIr/uU3jHRwrZ1ZmI4znNF7e0WwiqDzr6bXrwJGKLVQrxKbYIA"
    b"AnYkFJoJuAxTel65oLJjV98TEhjbHVTJp8C9m8YARKvBolLgM2vsKidrbjnjqYJ9tw+0br7ZG2j8Zekt/XYlmw1FhK/N75qh"
    b"x5iQmBl7SlJX5aY1/inabBvQw8f/nI2XkBJTX1rfSpFVnO5e0dfxgoihpUjtc7D4fliyMFwSGudtFPEVQzYBQ3vCvDWy1oaP"
    b"MB8+A8GV9ZhQoS5pygaupTup2xlJsyhn17kPQ6IdSHH3O6uPsEkMvBAOK+HwmDFDqIapud5ujPa+DW+IAuqEKHHi4+sYFXhR"
    b"zZ8nDmK9uWjyqMOM0E9HKEWvXFjd1bL1gNzDoHEC7PzzFV/PHy+6b5vyvTi6q7j5+nW/z4pq/VAU1k4Pe23dCJhSBUz73lyw"
    b"TK15LPEduvSnOrwTPhOrREl6NZIvnnIIPh9ceXOmbrGokteLuGPIhARzGXO1pCVNTgZZCzKnS+Ol/AAV+o27wkijIJFsZ5PM"
    b"aUNbDS+Y3EPOboMa7OQKMKDthc19ydGMozb3F4yUJ60w3y+Yjf6arWI5LwYYvKlyP4oNUsG38udaHr+aMU7Bxr+AvQtv4+s6"
    b"e8spt4TApsHFHQeMqkWuMa4zTYMIcUPmVqqAorq5wgjI7bDcH5+hCn9ihLS3w2EWbcQ4bhNaG127XD3Rs1tyBCxRK8xopvZM"
    b"cnLH7ZLGJbph3yWTDXFXc50ghHyuP7Ls7gaYOZQqYG+o3QGDwJUS2MCcROsHi+C2jGwjBkxqdZNlSNrFfZcEmJY530stfD6F"
    b"Bbi+vgOC/4B/hHR0uLygzdHornb7I/soX7bYlW3NGBaDFvCmWfLXlgt8P2znRPGjQFFVrNkuusbVV1j5GMiTH7bahZpqXf6L"
    b"h7w0JjG795RgQ7q67ZggPOx1oNMDgD9zY3tLIgZ/2cMfMNuFLeVa8IG141XOpP6iwVUvT2k/1NA9lk1XBvtTxZKJ300Lnm//"
    b"hxzgZnZhdrzUKdCSCtsP74ZbZbKx0LSS5etSxv9ktBJriU7L29tQlau8l6cKIll7Qhy0T9wnSNUOg4XITBLyYkiXLU2DPv+N"
    b"AyIPaaJqaBWMfMxnyBcV2+a9S65Ih9cGEPHVkXUVT6v3AMUZNMbu8wrTRByDBy+RI0nn0Sv/Lk+gfWyM7yCbq1OzFxNv9KXT"
    b"CYHR54UsL0CYCFlJVd3pdCl9lM09cWqYdAhx8JV2vYQqFYIu7DnfM2p3M+SGYxcpHrlNWsi3uFF4nR0SS0lL0ai1lQTH86IH"
    b"5VoUIe/IQxuhhNu4HWsKph3ORdD9cfE0c2wa/ArCsY1FTMmHbmU2jKWO0j5tcFGlAet+6NVqrplF5wBiePnJEbzWjVNWWf/2"
    b"ZH3uDR6Ko8vekFhh1ByPPJFAqbK0NO7vy/vY6IpHv/ORwoJNUpxBHfVAr5D2BbLOHNWHEkFkkn2GKjFciZjMg3tA5/Mojykm"
    b"zSuizxg7VDTsPBN8I2xlNkgUwyIUHAk6d3CvQqCYHCDNLMy+WXbMZrENblLjVf6n+ps//yWEwaXzpMEFjN3QaCqsWzF9+Mj8"
    b"3PvnioklRdh++b96rMCbSkyc/KfCYAIJglXkdJzIC/i/xwFJKWnwr73EJnddUbl0ECiFzb9VNtEwsbIpnl7OpGzP/krGCpB8"
    b"2hxVgGDtmB0q7+v4Nc5r3F90TsdSflaQBkC00y0QFZBTcZO4gTwMoVFUOFMNXglzHdLTqJvRB02WJs1V3u686+qxixXOslB0"
    b"4bc2oPYey1Eu7WktPd5BQztDGo1HZ3Q27WfsgpcD5BuaSxbovFaGROsRZWmkUj6+94XtENEPgCYX0zHR7TAVd7RFOyPTjdWd"
    b"72iDwnb689QXd36IWCV7BxKg3+5dc1ttAPZiKY8ze2gYltwSfqjg+DRX92SChZCZcEub0Qv9x4RkB7/PiIvdRljQzv2Ieh/l"
    b"Kh6it+mb5769r441eFYXXZY1ycEnwDLgC2ge8PiS16risuMtGKdZlShEo+1k0dR0SxiPOiWLs73AWp4JmUV+cgIsgX6nxDg/"
    b"NkkiF/YI77mDVurBVhqju3pXXfVtyYax5Gj1vfAmQUt5ugLQPliqoVI78Uy2r9nV/lhjngyj2OfmQ23jHkybeaE1rnfak5EO"
    b"1zpwORL9xrxTPA5tBZOvWcahmbLz8anlbYS84V6ckVjqCKYK+DR3OBx7GDRHrHR5mRX+UQ8THEl+0sMXeYaLoXOXdwn0P+zU"
    b"PZydjx2U3+Dp3MLFNd8OQiGRYx/KfjfmGQfBfRIAkDccR+1PFW7q/jgCcm3Kt13Q0NNrFwWZ2noq1AISssK1zcGnmwiD+Enz"
    b"t6qYuEUXyHodVlkh458AR/FEQHsJ/+MxWi5aKLFflxQECZjGwiOMJPB32RJYQrR/P/3ngIkL+jqT9a2Yr+n1WuOr7Z9TlhJ9"
    b"6dAMWFlsYsL19GPRmg6AketVhZp/e4HiPO85zbRZ+KXFZLvZgoycApbjuCwtw1ThR9YPnkDVBnLTKT5SgMfwmHrJbF7ZQnFw"
    b"y2ABONXy9vCgqr7bhFtwOhFHSSvsgHBGY7+puYsyShLPPjCtsFdETg7KN8I1TTrB8eAb19Khc97yBfleS7NOB9TGSqkS7frD"
    b"/dJCOk+40oqysbtCjPhA7AJ/gbB92NY8D6qJ+Y9yy6IvFD6mk/lzvF79NQ7kCpKjOBbEGKX6rbpLcRXTuJwCvaDoKc89ifrg"
    b"+UQVVsB7TFrmKah5kKceOIY6u6VfgsS3aQkuo+1A40X0LB6LFXW5f6WOyYLtHXa++ycugiwVbghgEDALm1FfK48b5IqGOsGT"
    b"q+CeNJspG98Frnwc6bwCDRdkCN9CV+UsTUts9i9zA+6Y+ihxcPvCzScMhGJfkeS0V/QOBunSjZRoRW5LCD1S6AF/+MOf7LrS"
    b"JeEJBWlvC0zYN+AfaVEjbRJg804XNchlb3qlbsqDi8ZwJT7i5Fy/orbSZkGxY+D8wQE9Z2u8ccrjQwGMkkuvoZExrpYnFXCd"
    b"L7U0yAxAJ+g+/pweBJ3P4GDHYIXdzSewr7fISNV5LSFJvf+cQelaLO8g264vYrC2iCknOauxQO70+KIbiSknYLDcXyolSuba"
    b"+FrHy49bm8k+0VOcPRoZkJBr1FnRmaKuTCMNoM4Fo20U626KxrGiRiq4KT5Txlz4BbZqex4udiMCn5nuhK+zUBHlFIDyh7el"
    b"OZlpLoN2vqvFcduCND4U/InrdH0mUA2MqLgNU/TC6biSpBVevvTVZXLMJMYxNruriuqyLofqvXCtWvKUw9jJpjLER5Ru+z+V"
    b"Y3SWUFynlTxQINqHDv+q/ZRcnxfajyM/5v7sl7w+DpalavoEU6WwQ5tpfepWrxC8eBfaptZlbUkjxrfX7H8CsANvIrrBu7lZ"
    b"59Lf0E8FXMRJw7RX8md4Cq6n9viEWLVeaI0KPGAelLFeJfY/soU64+vK+h+7HRXOP5nhe8eIXG8/Rf62rMyWGQcJdpYvhdYr"
    b"WW0rbicdv4BB4FFZI3v2JMM6bWqmNDYt1ymu2vGWpy5bkehhdQINfBBkgrGLQItFa825kobB7wgFlME9G12EE9O6SH3CwkMA"
    b"0PtUHLtdbW/kK7OrbxU/zNvax40PPO7a7fybjo5z3e2oIEsqwd/HrqEnpt0LnEAs6kkmX7EIjId1TCHTytZxlu0Lt9/VL6lI"
    b"BkpcTc7NMPqWoaA2mc6Q3A3NOKj2TzolWd6WOaSrjG0PAtD/Banb4Zyjlp36oN7GkSvJsygAlpsyGjX2PsqwES73fXEX/p5p"
    b"tMKDFohzD/aTkrkREPa4FIrYQ4fti0g6wfwQxhD7I1H9IpMPuz1SbisxmMFigTdZC6gwRGM/a7cEYIXwNreH9oQdUmzQhPTs"
    b"xaCj+L1k7W1XglXIBQLhS61KDXJ2x7kE2AJWTwbC3srUK4l/dBg3btY8VCu/Dfrzc5La4Q0pn++pzP+nCvEbDzdpSqYjZcCh"
    b"HrMQn7f3A9gPFvaZdP9sdtNhwkIzs+N20KkRoITwxFP1sftzSSGELdO8L7zgbVf1J21eI30YySmvZsagVVpEXyB2EF181ZBR"
    b"5Xni4uJqgaA7Pa49jKt4Ru2zaFUEbwXmfqbQg0UUpuLrdZTx8ElqRCY5EUdEsTyrdTul51YKc14dGmspqU0Yxv+EaJKBsZ1t"
    b"Dh1mtBuatgUk6pFySlFzQYyl3Qgb/VU/yqoJkByX9DnFICHJGVVE48mrD5F7qeDcLPzSQigVszPIn9CyeIFTm4TXreKShnED"
    b"acHYWloIZ0/HAFl62u0puD0KAXUOKxVsWONrWYZJ0tgT8Zke3X3tV+GYHkZRvgG4V0Yd+L5SBaUZAxcxgXT70OahxyFXCdtO"
    b"+kCAidhos7RyR/KjJF5c19ENy8WloURqVMrF38659iRdr+gZYuswtUrY0Ie3f1q6TP5yIcUifqZYByjDXe1MaY5VPdswbraM"
    b"5HYquNPjROpRcqFKkSas6ktrbMYZYDAefz8G6lgOrZikXQW39OMR4ymB4cJnZHqOVlnnKXeWXX9wZ5ypmv0+pWP869MPIE+g"
    b"9APoY0j7PHyyqooE6lpG1f9ofxYGwJlw1whq40aCj/2slZRyFFHfhtXMEGZX2Xo0ejL0u+osUfhAoNzQYop7woMMudm+Fv9X"
    b"Fu3+Y1zqB2no8iqv7eeeEV1+1DwBsHy1U1dsreKcfYTruGbt9BC5tjMwtI08fLDdISKKtJYe1satTcEUHuoo8M1H32+sUR67"
    b"9NyXCntPTiEOh1xNrInW/f3qedXkZ/MjXECj3Zpf9/Ym/K0+D701CLCe8eVuGMLBEMWyrokPsCM96pDTYM74RP2wTzFmIlc4"
    b"UrR2Fk3Qa4VyY9RWltw2Dj88v/P9XZHlt1xAQstIuiHlP0ct70/lb0XWM7HvQ0HHGeXczxY+BHYzMDBt/ZzmpaVRiX3u3HJJ"
    b"PuntdpYgt0dgJlrsKQbIL/CyYZHrtz+qsvld/jrEMtGJYZKvnO4ZiPb1ZCIMjiBRj0CRod1pt/jMLol9GuI3VimlnC1y1QkM"
    b"cM8VZ/fFqT5pyqRl1U8iSWrQNIXKfzS06HPLGW/qTrNVkKWl1lNDQJgfz2fVtuvg+Unv25nUcgHDbeIg6QfiFMOGvB4R4sFM"
    b"edsHkccRjjLuCp7BVGnD4qK6k+LKc50p457wGlUQk9a36HljAq5R/0tJzYEpNRJz/l97TbeTq4OnG4/0WWv9idVDMFNp64Ga"
    b"xvixJZ8yDtzft/CzLYksoIayHIAvxVo4nKKy/6LyRa4u9ZGJib2Vc9NmKSSKm81IiMRjXtQNMOWrDyygD2QKkqcEkwpY38R/"
    b"OjjbFv6rTY7QMP7xePWq3hqQTIYSTv+GM12eU/Sqm2RjgNIMFuTZ8pFSLmJS+MNX75dy5WFFdnvWwTFyIxbl13KZ3HTzGEIR"
    b"nAKQeXRbdXJJ5t6+QPIU2fSPXCufKuoPUjxR/zLoNGE0ps/ZH5FUt4CJnY0E18CSEHqckql13DOU2lynrUArdPDRfYPwGnIX"
    b"PKtZItWCqVugXMkE+QYH2fz0ZVSskz5Xmv+R7SwzCZgiLBhCn9zzQbx6G5hYLZyO3qRVYVAHzVB79gUwgB0Lx3D5cLqIyvG8"
    b"fDn/ptrky7zyl0PDD7uTNgxqrt4nYI1RvM6QaCDmsa6ALLFMg+Crh/A4OYZW6aPQM4NrZu/rfa+tQ8c12cJT0p7pCL0VG/xx"
    b"vAMmYKEodCtnRU+uatjfhg8Tsns0812fX0yBGvgKJ1KMzQYtc+G3n1o5mJ3b1t1htpFoNRgfw9LQKWD/C19NPcPlWVXPhi9/"
    b"7HocrDAU4uzdZqWA4EJvzRxq5hAcp+0RX8lzklg0/b3Xf8hnr01J9RZbbK4lalf0GpQEgpLIVk53J4/O56Ix9R1derpiL9MS"
    b"NRF5US9MgBpnd2gKwJ2rw5j4CYL4bGj9BN1A9cUrKjNi1HyMTJZ34ZlPfCodi+4wO68hDxT5lf6fNcpuu4DJlf4YJysLhyj7"
    b"r8VVSDUkTvoSDkDvpVn6YBYpShTghn4gMLM6lyXSY3Ik8dziWyi4N7sfwaAldLU6rBRl74CVc8WpH2uAlYxFuMqpzGqGHIC1"
    b"o4DZlOGvslFYom9GLATm80fUvi+LARsvxyHcrkhurncNicgmvYJWm/sUlFO8uzf2XYFUBdzyy5bJE14RHPMcw2Ba9ncmP/sK"
    b"GAlPjGq4wEblIan4iVRaE4zcLPKeajG0Hlps8mDczU9wXQ6d9Wa9spy1B2EjI9Engiy4OIN/b29FgBNTLJWQPZwaKznJi75y"
    b"242cLsYqG1MhY1y5/9IhKxivlCB4YhCsJo/mQ2EwVMNz4vDvFeaS+3tldlq/r9AWyJPEHGD2o/4nQnhnuG2yqu35wM5Wb+kS"
    b"MOJ+UwFS2YCp5Sn+wnH80dwxRrAQWBn2fu5fgULpy/xorPhuudYz2ZP79m5kcn6q/xFz36Ls+cGvXd8QTwVgkKJHkOeYhGSP"
    b"i5/i3Aq7r2MGTYiKgSyxUGXR2UScqehSnxuf8mlyPPFIN0Ad6/lMLmkVZBYhSAPIkizqRksQeXgz/n2XsGnepKoxgJvyN5Jy"
    b"+FEm/6zhOVuxNMYxLPDNKOA2w7l6JZDMHTK/VbwmtF9+VWSKFiDJ6ezSMhQiIjfuTuMPtPMslF/QZh/UTD/SB0/tpU0dbIf6"
    b"CgjKhRZi4BxyLSF2L1MrY6Ri5g3m2rOsfS11+zPnm/qt33mkPaLP2up287fgPUeLgrUS64nUqSfORNbpHUPBZ6MOftuXwHLs"
    b"y6YUApY1t+OBSyz3Ua6CtIYe1lJF+rY/+Y8FLVxg8f/gzFO+O8LqBl3H3vZ5a5JwKOnc2oew7prhMBUXR1FbkhBj9LuutDFB"
    b"qFfUtgN4UbeUksDEIhptsNt8/pkJDJRKey/ii0V4+dslSCZKTWATC0lF/M7ZAuidNnWUqvg9Sz+DE1xY130Mgj+DFLINe11f"
    b"8Fq2rP/eJiE1N1PlB2C+iopkF9SVqKxO7vBxfjdCqYfwM1akqUGfXowDy0rXCLsaok2Dg64fLeTatAFb/rf88N40AvL9pX8S"
    b"uvJ42BOzevBdXYr44zbAUshtoS6JMNQb/QaoFsJfo0YduZ4uhv7rloK5mEzHvUkLSaF0R9NoBm2zOJjTkHunbQwAo+cXgj87"
    b"mqGrR/W6caiPiVqKS97LL7pu9A5Rby/Ax90evYxSuBVJmJG12oQ8oJfncQxneeu9Z1R4zfY6Cy5Yj0gS4yNqcfxbcX3lo2EB"
    b"QxUfbW1QISGgW39XjDk2FeVjMMTGdZc+Ywy6ZzXdBRIfX+4Mq1OvCWK88zEaCtmmWi4Q0DNCGEJzSN1UlkgJjCrtbIDMwxhi"
    b"oFdG9I5wxnS1j09z2F7AwbhoNxrz8F62aGDIv262amsqOnYIohfGgwxfwhBdukbLjEnKj+2rL8yGl3O4BweEkfJsDNuQsVxh"
    b"mLlo3kPx6JrqYnRNJy0ZOG2XMI4V7SDviB/iNX4+/k0+CHNwOnQat9Rxq+Nizl/ZP9O5X7CeXYD5+vP8wkMWMcM8iWhxFkBy"
    b"um4t09WNMFxcJPTcpOEVrQzOQ3tL8Y38Bg5ndSJjL2I/AHjE0ysj7uDHvseSqIY3W9sF2ioPb3DmJyuFlCp0pWJyQNQAcuXj"
    b"0vdvGYJtTj8pzbHs2ayn+UQZgb6VroSijD/AhfM0pHjYZgEqKmu+es+y8qXRLqwGUoNGIgvWlPYZjclmZCRWYMO3BjuoE2wm"
    b"FJBryDBEbKuBC7PmNmdB1TTJwxuD9ZgAWLKG2011O4mPui1X6WvK6E/Muex3FD+HcTuvMQ/JP1Gjea6RpRMoqP2PdLD0Fq8J"
    b"+qi6Sv/acgbEIQnSUYEqH4sw4xPbq2X1I7km0N0o5rWiWzr0pClVZump7DDx5zNdJ+eLK6BsyzWLEszgPvHqwVsl7XF60OVW"
    b"Znk3cp7GH9HirljoLoIwrKpB+SVcnzlN6p/qRNoYlJ3F9YwmS94OO8DdFFu37Kb4nEOlFMH8HtShqy+1wxUQPHSoiLrm0ieV"
    b"BokvSsh2dWIKZG6LvKlxKU32RlnRMq99Oe9HwdZ791mpUOBBkDPLd/Hq5vjthRNq+wE9ilaFHJnk/UePaqhBK9sgc9HLdui5"
    b"6USOJ0/qHMLWjC8bxy7qbWcoS60VUbUmqCkRRVoJWEYxmNzTVn+2YDdSPRum/j8yO1TnEPEf8CitNMCYfjRRxix2MB+hOMDm"
    b"cyYWTNwTUV1ENKfU/ZfZWjgwhDZVDBxAnnoogc0k/zp4mO8fPivGyii+/4uDpbI602n2PoEaetFOM6Ykth1udV0c0xexZ3Tm"
    b"XNNn/9QGR6w9C9/2A8yQQjhf5JSZgCY1Iclz/YZKcPKmxGrOlz6urzbYGuCVOC+tOZ0mCsxic5D9SU4XXD4kG0LQKCmC76xb"
    b"nDhO4qi+kbHU3EdkSa7D7hX/+xyDKZhjhB/z1jlyQq58exzJre09FGbns8qoeN0KmFPmDJNP4lTUm/v39ZCkC4Clffb5KVMH"
    b"dn9jO2f3RJQA37lGh2N7o1P7wpLqLr3ZTH2YibfhPNI6HQ1wcP0hPk/t4EKbzIGqEzPuTjufDH9iR8qGvS8jwdSyXKgf84Ru"
    b"hOr0tVsUnVOP15ktn4h4W9XyXyFbDdxGzfAI0CU9oHXRZhzSlU/NmWo4elzRVPUF/ivqUh+1Rv1yBH9oPhmCCitJNde/OKwo"
    b"ecD9eZXWHFcROMD/p/7vMuXeVeLtJubO7cL+790sXGvcRSKtYEjwMp6olIcbzgC8BDcdT9E6HAkCyCWrHup3sUZC3v5lC3C4"
    b"NErI6vGBcUjOtDyaFMd35NYX4HraUM8R2Jo1GbwDdv4hPEXb283nsTKk7iDiRhTQdB5fRJYehIpwFMGA6gTJh357N48XtV35"
    b"sKlV5OyfhnOGPoFc1KHKsuBrDHBMEK6qn+zQ+pcqrkdrFBGSpqga1695cQPTfrKZY9Mitc1QiXRUKDTv4ltdbYzGfH3t94z+"
    b"XAsID2wV5FjQj/FTJLC88rILIcJnoEWYEZL2rEh7S1eyYV7QiAgeMxAuKSSb41mA9snEfJqvoiW4HBEMXzuwaKUrqqWbgLKg"
    b"K6qr3wbiNcGvckvKRQ6XwhvphXegxI7llRf8JXgiuR7GUVOAMy7I8L8iD8FrdanNRuq8ffWTEXXXkIaPDOaMxyarRIjf28TG"
    b"BxcaIzDKjVS5tM33oI/ODtXpVZ9bv5rwkh/UCzneaNDCP4xdB4sYc0u9ik34F4MvEwxGruegtQrbMzXxvbUu7FLVxNnhlG/p"
    b"y5gG8TMdpDaY3Ok0R0Mo6HBeO06xEjqRGppnhvMAxO7FhWFtDOwVqXYG3icOrK2NkXIMd0kKhuiJSz6qaXsReyDiPWXEVeDT"
    b"FrNFaHzpbqjP5BF1ueKTKPnYiwIpc2NodIqxunfBeBKhJ4BcCZ3DC9y0ruLLxB3SMHr/CTrZRsimc7/wFGWsC9Sl3anZK3yc"
    b"PeEPnQkQsCQkbIHGxWHX7TUttDqhwqYB0JsW/FhxQCPV6N/dqosA+3uUwCX9+U2wGvTbmwRHV4blIsIFE2B/ePqYkk7rA1ob"
    b"wJxAZZ5tWmE2Wu0u3BmomeDJcAUzwEWVhra15Kn116Hsn4qjmGU9EUSnULqfnRf0dg18Vs973utg1LscJCatAXDu0rJN/etn"
    b"ncd5/8VXpbVZFgH+eZjCwn5EIKUwdMdCnObgC28QJ4i+5DKl34x4jlf7vOlTI1/ve6lJuEZ/aVzZsF8IRE7cdGn+fjGJArhR"
    b"FMcTzewwkEbRXcOeCyLYji/dBFeTGBgPBpWXtSPdAZHU7AgbkjRkqeiTEF/d0q9onzRdCz4jDpz3B2WTNQwD2m8cyVgBewSw"
    b"PsSmS3YDB2lNUmNzMlGaNFGAH3lFXfzdq0YQjVCEs/CCstZdqzjOGB4PtjcdN0lSH4N9dT5ymbDAn46qpCTb++YFXrx9ZsxL"
    b"ypDPjKn38arcblDIRXh5BvJlaNazORs59G/SYtr0gyIX7BIZjmK9TTdKELEcDuZVewWcpgFnQZwSo/KwuAWXKVRc0lscqlxz"
    b"6W1se61G2oJq7bQWL+AnEAkCvwB12rhimTegm0LQTyxxzsTBO7ltzQky6ZG/K7gtmiTc1QLFMjM/7w3t+KvEqbIcQjzgZnub"
    b"pAsfqBxtqrcqwZDNg6Iiwgqw9jEdUMJrvlFux3/FwzOvCgc0i6B7SJa+BPET9jCHB3vkd7Uoca2zSSxpc3A/nqMjPiOOjOub"
    b"sij03i/+LGHmgzlyatPw4jFB8EVcAt720HeURGahKm60NBl4Q+jXiMUZm/UsI1oTG5o98o0BbLO4Zj/Kud74bodYMnh1fAjA"
    b"iQYU8fsMhWyQFp8/X4um+Y1xwK/ZKcpohn4TB4Yh+R393mj6S6kqgKOVks5Rhr8QhLlH7f2MbRIDxnBSsv1/DEUy+A6JC2OI"
    b"wh/67a5DDqYzzsfkypU8j3JLRollUTDJcE8jl9KoPeoBWJfDLNZDcMGVz8DPcZiYPQFzeNu7g98JDWIQdTSCDvVtXAeJDn7N"
    b"BQUwfnFqJrXyufiPu9Eq5Can258cQCUmFXilkp3M4W1qeGLJUjuEXRacH1gmPq06r5pVj8Z1j7WndFP0uBAQoIgfb+tilbTk"
    b"lX0p7Dda0s1NmzJJ40Cf0TkdJoFsi6p8+3f+Ruusqv9devYQNYxg1BZDal1LTTE+Cz8GduEowfX6xoxqyNR2/hLv/m84twYv"
    b"orFOT0ATDHUPdqzVrhUV1zOEqMcOUh39oIUbThHUajahbG1bWGI3Q0hq07y9IkK+9GSGdkNZ8HJUAadVPM3VEUa9ZCNAALwI"
    b"7VoDb8o6EGLvi7r1lFN3aQOcd01iGzIRC0AlPQvjZ1LUlejPr6x/Dwp8ntBT/BVU3sY0OpgaZwhcl1YYFZ2fwVtL7jmdTs1c"
    b"bGnSlOhes9ai8Gx5Ru4/rCCgwz6WwPp3PRBGqVEsBM8yVFXNS/UqV8+fL7wxv4dkCaje0IPr2Q0sSTNNuuqQZwgThvJmNkRn"
    b"6+xKDtSz2XBgrT4xD7NzSDJ/hHC0UbH+Xs9e5vFEHUKkVI/TW3tq6QVm9PlWtADt2BbeMsAuk827rsIFnnYzd+nwxWKms7wu"
    b"xo5GIIEkLvTdLQEBJ+bQam+4M2pRZnNqcWqHlWSZBdkKllDtrf/Q9qfVs0t0FzxU9Bq7XxeyiAqgoC15glVfm5DcsbLHjIX4"
    b"0+Csn6eQ6wPFoptU7xid/yvDv+bUQIz7ZKmWcvCyoSRRv6GuHv6zm7QiM5/js+cDSPfs0USwh25AOngDV4uj/lVn0co2zwv5"
    b"q2IxgVht3eK51rwLt1WFBhoHJNi183HUADlj8MEhgWxFOwmUI9WUmW/7TPvhTiCN5xS8DbMo7BXm3jmtktXxBEIwrK6Vw11W"
    b"wMfen5bnbD+tDGX5Pe6/8bgyrS54a6nYo7abHwPInEk7NsKnpsj0mVj4il1zzvjzo7Of/h7Ytmvq0BVhX0+P14kUwjpJLK5d"
    b"l8053InrZA4Ikm52/ix1bB8HyOi2bFnBNm3MAoVvR23eAdt1499l8Z10Ni2hhk2P0BA4d50NVKZFVPbbqF83KVkiQIohp8ng"
    b"xj5iPC9CDZ/c57FGYxZfKGWpjtBTL+UkhWrabB4UfoBUmStKIqWIy7Wud2YVWMEBp/6ou1kEeex8AOENnAzdqdtE8Ye583x+"
    b"Yf/UIuZjDsNtkFLKJETIMu+KKCVy3X6PlUr8dTXl+fCrMyrHdCvtCHj4jLjk6Us3whaYh0bSZXWC+scbs33vJ3lpDKjm7dsc"
    b"1afizfqy6jBvMEMLPNEiV0Qr+jk05XkZ8lztodqHmcYn+Tm3QE8bWUJzOVQZJQb2dukiA50dK1r7RZ3Z480mbiOWyLS6hZJm"
    b"XqrJl1I6wNI0borYaqk/YvXX2YB3kcRXxni/tZavvFYkYOK2jOGUr6OyUbnmQIdj2gXlHtHIzRh4xFPD+KmCO0Xn6kVAHWNs"
    b"oiXV1vxBlDAJ6N7loPKj0r/hjyklA6TTz6EQIJlKpZ6458bX4ZhWD0xNZEFqfU9PRc4TDzWbutsT0bdu/lU1Xksz9+PM4Qe4"
    b"kayFu4Zk7s5QeAmyq6iBCxWVoVXVeOeJiqynkGO4fu2DKhIV9sgSQMMs00dT/gfuc4/nU5W29wsuNI/qV+cH2laOX61fnlk7"
    b"f+fV/C9tfI5AJTGlrFfGjijgufLzbbz3QP2Mt+umk+V9N93S46i7/WpqFhPzgNogITXARaK1Z8NHr4Xx+80sCg43kox1wifB"
    b"/jOfrNKzoe89wJ3S3086wJnTwZPF3a3lhNOgSpgmeF6MFr5lT/FXxC/24pWkpAu3StrAYwXjSUzlkOAPRkf/FOnHVGds0rRR"
    b"itbeUEKSiBsVD18zt6Lhite1Kcpaf398r0TnJRCbcHdo8crpd8OBKdqdlZ9Rz/OlycY3Fymy+XtjV1GmCM3HfPzM3idp28xj"
    b"rSCL8Cja1X/PmKNhx4RztlRcNbJTgGu/Z8fWnywtFg0xOmRaHaz1xJOEnZ/y5ZDZBmNKDt/pjTKl5LEBqJFC8mUgqdR9LR62"
    b"6Kr91cqzGn0efYZIIJ0Ug3mlxmlBc6b3BQ6ytF2eyA7zQaIPa5uCWzTEIR83i3R1LGXbbW9+qsjq4TeIZLFtpVumJoRtP0Hy"
    b"UHBHhzIGZ8Thy9CqRdg9kdJGU+z9/a6PGejS1teIWp6UbCW73XLmuQlmlQI7iHYssdKJzqv0x+4j9QhYcTFv4Rl7TCIKMZbc"
    b"5CVkc4dhdZpsI0gKdzjV5VQS56mroaIwcVV1p8+54YZPIjEzhgULKOYt009nEeFhbz8Dt/LFNJNJWxMsDsv+OrKOUUUNCbUU"
    b"xj6sMwUjbCxU2XP1xZTaaW61XzwoZLiIhatzj7Ilu+DpyU6koGK6F0K1WLZFqHS9J2fdZHGPPkjZfWmA4ci2V73QaraCdqBQ"
    b"3t4BCda/L+zYoM1W5CB7+dcLn2pzIkAl8PblTuSP8i9VnqcHALUO7ViBHvUr8PHx7wg8VV5w6Rrfn8yBU+1SUog9SonMDG7Q"
    b"qF56LCfHneCWKRP/znoYdNZeU2Dqsn+szBYPy6L57nlH93WIEvNVrEcSLGXGCh1KnjcA65BcvkYUkN2b0i7SEdLWV3/wqr8+"
    b"JmabLxp+XN4aQQ50dglVAK4B6IWh7M0qVmwBx/F+C6d6FcmZ5ofRfGRPr3EiYzBZU0pQQuu7YxoSVKV8kBWfUUZvS42ByM9y"
    b"QIZxj+dKJKZ7tkFTigYFVCBAz/vefDWrKdKkwk1hdkX+f29K5d2N7J8vD2tI/mcA0pJJUOZNP0zyQgccpTi8ZQW0lSrCxqNt"
    b"xiXvLoa4Cz9HCOaWEhkXdSfA7BeOm/TELJA0OksMZtGebISLJMUx0IJZd5M7HDHifSCVTs8IpELt8XcAi2n6UrqtGJlstQPE"
    b"PdvmaYKWPc2FyxWLQxeysHSvfCJz4x352mCn9dUumhWPh12evByJB2jd+1TnqjhrAtsq5o5JQGjcZJjBvKC713HMP857epWB"
    b"8ayT1Hg8HZtjaZaq0VvLrCiR2SM56EtuW2E1vo9EJcYYjsxDsenFh33Y+/17KrsuP9MYVtxajXmb9WoNIfx3j4DgyhQ5Hoxo"
    b"w8y5TZUfKYkmAr7teB0tkwbsT8DqSPuQ8t7Ilw5JeJWARpsYTwPgE18ZaecZCN9HecnLLiUQ/CbkZGRRPASZFvx7RWQLknue"
    b"PGqn7TY/Aqn//fwYY03zW6axXOc8IFKxujYczDuKmSgJveDf8N1vU84C9nS/xO+qQ18zD2CU5rYQ5D+OQN/6c+3UK4gLg8GT"
    b"YAQuejvKXnm58Ur0mMT/mjvZZdDp7J2xGifRlhv45vwIIhxmO6/qZvMrJXty2GdTy4HjWytZRmGfYP/zx7CQ03R6aHUhJKcX"
    b"8IPAp3lnJcMab4F4N8lgkcOcVtI0bj42TNIFdbmfiNLmnQCQn+tdCah7l8scCKcJir42NOX+ZCxAl8SKwlpZIP8NNXqXBaMD"
    b"1TME+zPiFfJb3jrM45qWApJp4fV3LYYefKZ5IEgoNx1P0QCCaswFYBqqRrMGugNsOR2AOpdtqLSdV1wK3Wgq3yCUNwt2O9Kr"
    b"imT8c1KFEvpVbK+RYLHy1ZEDkOcqy8mJFIImhoSY7ojyF2PbST3i5kkmnwB2lzIHEydaB009mspmyjTUzcDJ0T0UPQgE5Eg2"
    b"gGlWxxXMGeaFRnh/7au+FJMnsBhe91Z2m+js90hkuCna8dKt8tQForTkng+cyBYbVqOUlra7BLTvekCEI4gbgt0BtCXSuDFj"
    b"MUHZCnrgCR0at7Rsaw4TeEVzNxWcf3ZgoixibA8qcbagvSW9SB9jHeao4md6kb3E/RMp2tnVB+b4HueiR1ftoplcfIYYGOTC"
    b"d/8UiVjA+HwGeG3SToTRObIiAyiYZcCtyZUNACzJOLtZ2KfHfIu2O/wYhJu/fiQ4wEYz2XY+Qdgc7k/BzKNNbWrvKkkDnYlx"
    b"vk9ToZwx6XXQIzqvXoOOiTJUCAIf6uSlYKs8LCwps+mkK6izsi42TCpffLG3eGqcUzZklR1qh7Uy7sdw3pjATD9rcSIYh/Ii"
    b"4TpvAkggXuYKrf62avYzfZRVoKp+W2PCXrBuOfqRWZdqtEO/1u+kbTmc898hcFunlW7UeerWrtHX6iEgEK3XFk4E0/X8sPu6"
    b"Q0UAo64nLOOS5pgs2kwxYrsiXI5PUuzy5pDGG3Chi8PVl0Y2zR7lRK0W868lzunKSjNVBtN3uePf6UmTChrxx7mIjFVjZx+r"
    b"30rN0F+NuDnRHJ0lfF6gExYJU3Iwj58ZMpUTNDJpA5oyP32y+dFrPOmPFYAuBCbZGfdfFi9iqy3RnyPPlN6U1vdHKWCF97+E"
    b"JnaZ9wsTLQZJAXkGIM5vYkxYXgR6Hh0cIoLbemdCz9dGoXLoo0bxA2boVdtStdeBFpBbQBoUavew/U7xjUYWAtnV/F+FDknz"
    b"uI6Y33xlUXrVuNtE/py7DvfhAo7OoCnlorlXnm441zJ/qfcPa5bMgUIx8kS76YGywzwFlmGocepPWS0q/+AN0ZZmgt15++b7"
    b"2DkupztK4BBYNEnuGr9ddFf8foUMzObkY2sznplT1dQqJ3rDweo20m+IyyDwgP/PyS1nKkZYXrH/dnRwZ4mRhI6klGzYVfR4"
    b"qtZhcuZTToaIEXoDfmMWGDPFOGoVZV0yJT/weTZElkwaogLNZbS60Zm78+GDC/iwaoNh+uSKhQWChShERUChzW+68xHXiUGm"
    b"qKWtaxHjE42cqXiDlbzY/REhTjDBTzFHDu9fhX8Zcy6+m6GNuC2q8nPnCaXU59ELVto5AVwYk1XRJA8Ec/u/aZHf2D32iKnL"
    b"S3VdfBE0VUb8KHH3w5eQ79kxJhQRN0iXHK6md0DFdLbTfBpZvgRr+Qi6LOyGaB2WfLHBbpfTZdyzYb2jVU6zizmKUOB6ProZ"
    b"nmuBk/+Y7SPC3SrlF/mjDmmI14n+ELb6RvJ3T71iOEZr7Ud61af/d0aS8IvEMVfjbyA4dgPHo2vdVqPloqknWt11enWHb+NP"
    b"vsKQabo5JVk9Gifrf0WFwfN738n5ZRyPyJSuB/jy0Kx2e+MHG3PZMEzvS3HOFb7GwLQQtKhKiLno2zSLHA8QGzHOFoiMyOeM"
    b"emZ5qOe2fleu/8w0Zm/hyUnL3cWCa57dpZe3f4gppN5DSKTOdWcPFwKElfs/jMpqNO4AO71rDXFJk0IhzSNsA7E3q68h1k8S"
    b"IZylyWX+Sg3+Yfag1fvvNpL81zk8vh33Ol945A6GUO1ItEjYvR7IJOHy1vICFlFBIpndOig9FLZ1ZfQmCWealzs31sG+MQmt"
    b"3Nyg9lKnGKHdRQPPHZE66VKUGeriIDwiFTUpZDsHZBBGVER2NEkc0npJImaGcDrr8kf9MdKxqWBEpFTEsRZO8O0+eAbPGztm"
    b"VokHiCsWIK1msEJNxl1AZcxjDBWmpZsuk1Y1JV4UCL5RQPLAeh8049uZnMfsZ9Lf0d4MXICKzZz3eveVXfc5mjfprUPevtty"
    b"BTsoXGrLGDITDSYEKG4DTfs9M/HElmpWJ+KK/ITQjJfuh7btR4s35YA8VHdcTWbkuj63Nq0DqmCMDRV/T2nBtX0Wdo1XK3CH"
    b"zmWHAUT4PlCQ71t2DHT5E3l5KtV1PGahTtasg/7pe8uozYhkOFtlwp2D2F36pP6NRvjjHbqcD62SI5SFw8I7FRL4QX/H/v3z"
    b"HzRhPVc4C2cw1d6c4HvL3lyhHK2hGj+BbUzKlSAwgKziPOxHz0FO/CG3nee6ZlYpPCtGXKTO03POdcQZF0Rfpjb5WzN+pzwL"
    b"2S+5IjXCHLa+6uR8QhgMwLCcnP5H7i9jtXrEM+NW5jKmYhic2OYIqjw6tiVhGPEGMRbhs0SFbP9ZHe/mxjh1/9RUHm7gBX/J"
    b"/kVgAwp7G6lqmJsReOj8dPDZHUWEDKclB+VYFwXbUbTbFTUG7MRVycA2wPV6ZqnF88t9C7UnFNnSfA18wARtoGWqnwDEUXI8"
    b"vIVxTcov2y5sjrwQXQ2gWJ1bwBzoLR2Emo+BRCqmsj+MIJ6oidux7N7nzb7AFBbZ2CyV0/FAGjZtvLoQuB27qn7RBw2+/zyP"
    b"7V3nYJFl+ujJ1jHpTaxo8+ThYjYLJL5oVoktvA2ddMou6FiNWPeQ4Nl1sMogADkur934+RNhvYeHwFucEqc7+Y9S7AQ090ZE"
    b"Znso+zQQWOm3tn/R9bkU46Pq9s9z3nQHjDRFGvAex28Hc0AHanUCW1yyrhW6AzVIgM/0kTQDvpZIBj5ZEQPmCiXaS6iKwrTQ"
    b"SXLi0A7M1pADkik5K7n3GkEmh/pSDy2wfliCfOZaoEcz+6S+vqscRnJshhWsoQC22tLr6tmMno9bis0gmHQXh325AaUpNTrZ"
    b"Jtqck1voMwUzXEY4dd+zFvFGHO+OAeAfTwhAZjRJ5VpOF2R+mQaCiASbF/Bbp4XsIWI+A8prKw8HYrhjyzOY7Ml/5lrKr7NF"
    b"+0QuzKzsDhn85vj5zJr6rBQoL23abYuF2BFinmzXGBZhTUNdIo2RL6T/bGd12sfewpvBBRYhvpF29ZG9eKZW4O2aGhFqpYoU"
    b"shujNwv7f1WWAXedzdYec/P7uQCZdwjN24nMddXg+QC2GFxL4b/XS15Bo5M8LyCFMtTDlf/HmiWvdbCXOjui7kW5crjV7lgm"
    b"ygXhrZ/YFKnjVuPE4dIV+bSvIcrlAXyFm0x9nqWX3vAAgT4LGUPhD3TzBQ6E+hcfbE/Zr2Fq84JinWU5TfUfuw35YSTHCNon"
    b"Tk6TQLInmOJNJVJcz8NW8kYPwCinCJoVlUO3VHgZ6ntVALje1ZLjUrCGjAuzh9WI/yi8M6R/0hqU8V80uXkNg6J3kLm/EWo1"
    b"F/IFze2F/KThuw40vErxH2aOLQKFhEGag+3+zMjoBbT4xdsdylwPpHY7cWFf/HnPsVS4VYnb+7/x8gHLR6EoY+bOSBnxEMYF"
    b"WfXyMeOv+HjyvgtBlSy3Vgwe8kzfyCgQVkZ5HBF7edY50Df4+2n5IGumHwnnrYTaU+0e07zU3jX0g2/oF/O7lHxCZvk/mRZ7"
    b"PiiGkDrZi8ik6jK9BnmgMupBUCHDnKmaMe8M/nnY8MuPC54nZJWguTZMoepEpm9sxjcn7QXoHXbOvNOv314oWLcEJqbNn/w/"
    b"lL9T3nPDOqSQdhUMbFmSRqs5dIEui0WyKtbAK6lXgxeaV5vDrMDqSvny+e5R4Bur4NlqJ9R9SksRaowR+6pwT/TJPnjA9bt3"
    b"0fMengnBaeniIOKxp9PSz2bCpoouo/+S77wxY45vXESqeCxPXMP9idz3AknY8tZu1uQGFpVIt1o1q581xPp3cAlXWIjgtQSB"
    b"AEunDvP2ruZHwWKnqfljNrjvtl1OE3A2esfVD+pW5cGGlP9G5Bc8j38Vnc4IHSjoebpAkBO5+vCFaJ3sNa7cZOz9JKswye3R"
    b"GBPZV6FXN3GfElaXUJQf4Y0R7YCLht+wUR8DxEChAqORsu7cmpj0aSlDYgHEqPfEOaRHTEIzYlXOZe2LFVcKn9yUD+zNmSVM"
    b"dCS0GpA4QEVD5h8LYa2raoDs1QRk2+huO9gaCKBviVTQRd58A/Fs5Uw74UvznhlcoI7kCabuwGDfM8zWHwqX1IRthoPDiIPp"
    b"8rg3Zl9tp5WDYnRvluMdi1kMCHDC2NARmREF6bSS5/76I9CWOfpDHs1hqwaOfe7ALjNxqMc2RL5ep4rEWYjIN75Kh0LF38qE"
    b"LQj7sq0e8LhwMFAd5Z4p0fDdjIChjG4ApSPyJCqhUE1VSVbCF03fRKCk5osCRjUBfea+NaRMaZiczP4zxyuwTNm7ZLVppucz"
    b"rSaNabZ4tZpUU31KNemq0qPNE5RLEvBKP/NaGjBaLgC1MDRUp7nHfm1Bx4B57phNuB2aThMfb1Zq53v2IkYlbmlEIRhUn+gp"
    b"JL8O9FsWTkP4uqvG8EEwhaL6OQW8qA9O7+G/bXPQNVf2LIT2nPvfGdQZzWOf1cK9YBIhiq6hL6wWIyj45oOIEkpeq88rJRQh"
    b"p0r8K0JzEFqVx3rKXnxLEFExJqq2D/ofV2XZPvQhfOXvM04xxn/Ye5ja+4Vnh2PHMGjg02fjqwxEhXqnpoJEYw+CAKHDl4bf"
    b"MC6310kuLr237Du7QMp6gYMoix4cw362bGN7zYipmuiDhtvdtxzeIHoYo37wqkUVkA+IuK/cEvlMYD2ZuS1FQCm1eSBy0+wg"
    b"Ksfo08RMB5h1rCBrbsiUyJ5ULD28bVTN8KU0bXPB3p223L8rj5pFqms4wUW+/N8q8EiHzHnhP11jmrmcO0qrc/sr2Cefy/bH"
    b"HtKkN7AbRHB7NnkDm2P+fOhCzn4tF6kG3cjzkFgrO2vyrHqbCbLH/VISbZwf2sWsTRr8jYiuxSFuLGa1s7WdX/QeemUoQa16"
    b"7YUegmkIop4KpGvt01cpEJhG/NB2O/OjYzaKYUDsDt6uZOWpTa0bICGII7B31By8+zHh75Qf8jqDfHBlM1Zqy6hJxrlKmzPp"
    b"LMuqvFdlCz/nkw6bUBaMUJT1j1UGERKk7vkZObwVmDsQ6tAGJ2bpgTRUQxHbFJU36ujT1iy//RhGcCeIa59T07PDGHdaGXa+"
    b"NJLCyTOVkyqhiXzLrSrti2Rxn3VcRTGrz1JsKlwPae85s4+HpCVE3S0nYgxEeuYhip56j5ixc+vgm7ZfeoloUi3RSllSftMB"
    b"OeP5Ob5jkyhTdTIfpyGAIT16kpc6NTaqAVBZ/v1W0m0sxT2PEqyOPi/dR5tGZlR618GakRh4dAaBn6LHbYVD5XN0Cu94UsPf"
    b"SssbHjv7QdDVZ8FDD0VPC95m0DFrylebsTYzWZpsy09iVLoqpqAFAjtBbUrUw3j+S2/xNOiaBYtYSdCA6msbk/emEvBG8qEd"
    b"V7MGiLaB0YAJHDyVGjkT70XLQUuTQGEGhbr6Ej7QXPaDS071jcjd3k0xv5h2utwuJ4on3cODiIXumX01U6oTkDNo1zArKkws"
    b"9ElakHa9So86uApl8u8VMDlqG5z8qRO/4okkqKoqT7JZQIzqKOzM26PofCbKT0w5XJiwsvQMIpqQ+bgKQNfAFD0BZkINIJjE"
    b"m+3hckUr+gNtczbR3vVzhhlpOS8kE2YUIQgkmGVbhXjRVZOwZSbf171h5WrSB79mFS0jJ0OkEP9DvAVHHG2BoyjlmS/ZwPde"
    b"LRgmnjKgZMn6UW/qOB7/NzldInd8ZO8ab4cgecTZQ0WbU1mIoVXDg+t5j77lxjUGx6OsPu5kkGsH/53Pm58GMROqxXmNDQPq"
    b"xpebS0lOUo+mUWfyjroJlIMYWZqJpS0CJvZUb+Us537wjEsXHT7nTURwWuuZfSBTAmBjkb/JA+3Z3V1fz3tKRvlcnb9wA1lh"
    b"P23sTncQqR3sv+UDjEY0IuVfxYUhb6MpQgdg+zdCCrIAylckNheXmuH2ULqAPU83RhY73K+eXMFfr1WhCoRF+5uRpJT2zcgG"
    b"gTbrTQqCPS+uuJFYp8gSIjziU4/8ZteVVCridF+PV3QVPlgg/efgDeFW0tzyeDNHR3vpi3ohbRkrzEgpK3faTE4j9npPKAlf"
    b"k2TLqf7C7auworwrKsA6/3WVCLFtEaUEAxDLROp5avW7x7RClOS94OjRtvvV14xjiaKwAdTUVzerbze0jPkzdlkqkVa83kJz"
    b"U4SXUf2jqI5llukUKGtll3Oi+CO5gE0xWe026ypHtMTII8Lby86uJBlColkY3q8S3c9miXxPkYrMSHh4dF44rOHuuxMY6dx1"
    b"4+3KxTPk522srXPUOjUjh+MoYq1z0us6NT7vkqxyugJS5ht2TwXM++EI0zKvBviQ7gsAUXHjE6UwiGFjAKaZIu3MYGM6cHsK"
    b"gSXuJjpPo9mDm/iqf0V91i+5zT6Onn2ATQERdJA1AAk4LB5N7kvai5XwIFQu0Uh45D4ZnwJxGvpOXM4lN4TWOp2dgQ/dliXe"
    b"/nvL6mNfIDzjxKzsckKO9l2XJkeY8t40ws0QYyfLc2jjljHoGXooU3M4Vb9/91pfu+Xal99dioihVd/k3tFUzwpxF7sJO6WN"
    b"owLHySGrxDLCKN81EetE04Z+h9+WBiNCe/crUlx+I6GXZt+8JioKx/8siPIfPnbLDFARPm0CYUG6t+oBqtBoXcqUY7xVRQBI"
    b"8e4vA9emdwpthm3ePp5t1vNOxIYN1JeNcZKdMVw6Gk0DOZhNI5A7+Q2xRcFg1+pUweQf4qpGxxOr40xOsQnNPSTjKgQksPI4"
    b"1YXDWqbt3pY+FlM2IFtAXRJ5fFgmxlNrlRB8zjvOcplToibi+Cs4W2EN0tdVsqVR6dirX6wJW9cTGEGJHltjptFmA6QIzUXk"
    b"O9mnOIGGL1ANv1GFHT7wjdwbzyXI3KLLMHEboiaekfV5N3FsoaeHY85AGZxjpB7TSlGxW/uHZj5fcJyWSR4A5/mf+HP2gPtZ"
    b"KJQurEqdCxcDQQlMqxZZT9KIs+1yr4c4UNAVj/xj/Cy7Z+FpJR/K1/WTef6PFFLveCVQMpgAFQ9vid2n9p6HRd5LJ1eujfaG"
    b"YU81ZenjsyXA9SpW4KBS3i4o5x6URwlFaIWn4LC+MPa2kGsdmsqZkYr3QOLIcK5a7LU4PRSzTwZ9kDe+VegNT7qYOgqtyl9x"
    b"0RMcS/idrGBOp48N/Ow+4kFXDxre79B/XSV5Adc98/NW20rzj3aWlSVyqgBidTD3iCKyyicmEPhkkXsZCmf27IYylhAXrP00"
    b"DUYiBKFzeqNobDPOeQcnqasunLJ1dDe1+Re4mbOxK+ho9SI7Lw3rqsBJkRFu9ae2Z0oWaB+F5lI8ZtH8UHmgPlL5jPKV6U2u"
    b"vNltxujwFrqq6uBlP+FQ8OYQEC+TbwS40ENX18utnVSysh7sZ+p+iH29Azm2P+wOUboTmRr5JqhiaCfOFSVQMrNMjhNMuuIB"
    b"+k9QMmnUdQ8TP+JMW5eue/GS9lr2korMmQlYoO69ueVE5CdkI3cxOLSMJ8CuEqV/IfibwPXu6i7yPxtW9W+xcEQwFV/gTL+R"
    b"Ja/z/BbdOQWV8aYiK7EgmLylj3zFPjzWc4TXexQDLLufjIzN0XptHSbN0Px5mDLb7d7vj6lORwM8TVJSGyJTzLT174jlgQAg"
    b"PXvDWqaacFBBGClnYumx2pJM02KKU2zjE0DjzQcYL9m9NkXthU/7XDNteSmRZAC9kOW/S8ONgMT7zh/Xh/sz64lDYL4B/AVG"
    b"NvoYcn/aTcEz5vVVmr8XIi7NHJFj3jw3S+YnLZa8b2yPupKf0m9UfhZ+94nUyRDQEhppJRIPv2kVBzjK1GUscUJhUtvikWls"
    b"vU+Zn5Ko60gvYeUukEeT09yaKP0jcs4lD4OXVTl9kgKqX8AKgz8P4Sa/u+g8rHsxocFkzlCi0+xGBhv7F8HHP1CuU3R0sEB8"
    b"Q6+CcA3X/5F6Ciw8wF+qN6ibnO5Im5xdK7lEK9JwHpMPstFHFequtvJHb0rOUFA6YO7s3yvdvfcFroc2QIPJe0WKGnayoO57"
    b"/IHxjhzpVwWytBbWswH9u15hHtrkuweKFeMKebR9Bn+hSNK1LTAkBlfBa6zB6Y0Mj9adix4zh6eDJs3b6NQAcHBc/ZDd/TgV"
    b"iwDEN08kHxQccKM06wJEkFE80jlYAEP8ppJSA4Tksale4DZ8eYFpzmW7IHTHGx3fRTOg+r/68KReegKIg8sYZEaIzOKrrebY"
    b"NU2eqTiz7BEK/b38bWkD0E9puPRytbdnQajXNJrYq+a9peC6FTZgwv1/3qLVdv1l0r4xw7dfC7abSj+yu93lh95UrVF/HkNb"
    b"arrncjBPr5UL5cwmQQC08VTsJoGrNsnq3bifqoLE1MSUShwE47fHBDt4LjqfmPRx4RYdNB3XH3QwWNg9xzbgy9L8WwE9OpiH"
    b"azDT6CysdZvxcJdfg55he8evXr6P2UbFfdpn0kqHoUizf9+x+SuXC0YY5nzKwgcTs7rnban3BNELoWXjfnQPwJOmHO7tqGNS"
    b"inAp/Lle0zYEfvwXtawgnwvS8uKfvzMPPnKnzDhSLxCaIHPU/bTdIL4hTWgM5m+68yltabxooZ1uBPYYS/f1WDMwe0NU0yUm"
    b"9C9griIjQ7HO5ls9AilRC16TElvhqc3+LstodMr0ATEyyGZUhbu8Uno4AjWNIzU8tYX2UMDU0KXjwEQynJ1eoa3uGoviE2t8"
    b"XFYtgv8IM9dA0nflsOI5wf3GzBEEd7t+7XIAGmlltNghWatoyvBU+m3etEvj/Iz9aQI6nuPqUa87FypQ7FinBtqIHxKjBxXc"
    b"AHRkjZF1rttuIqqdl3UcZyxBsbqLhpHVu53yihgu1zY0ZrDqe8mKQwT2iF3B0htXH4m9IH6ym+yrZxSbs9ZIHYSTBk0aIhq1"
    b"O9M2kwmSfAPjofViqfyEstOns0Dfs91Nsmt9/lPk3f+0zYsfUfPn/fXp1KqLqs+/OTWNV/QCWZzNGo2BU4JcsUkrUSMmGmAo"
    b"Ou/mvSwDWwvTO+p4LYn3cgBofGgoF2KxK8twP+YiCoS7wkYnkKNW7fdORS8Z3GndL61Okq1ExsVGrCWNFgjUc8HuTpdfiwyc"
    b"HhWzlb9ofGdEimcLEY/JV2h128tSF1jo3H+goLWWGtT/RZiNm5Deqf8PW2jCnsanDgfzcubhCpJXUXU37HoINEa0ws6BdMJW"
    b"vfzQOc5Rwza33SuudBJwYCCVmos9nC1BjJr7bkJ7iZ85l95EaxftRmcArHESN4hpwWaFa89yUG/dxY1dtei/VpOmqITKP5gL"
    b"0fHnwoMZE7m8zVt2BnXPu7S9I11pLzirZaSMM78fpAyIVYC2EizP9IQniV4uCTK//pxryrK6DYnVOZIghBxZOruAkm9piC5m"
    b"NOLXtJK/jAMkyAPHPB1uouYinOYkiHkO5IjHBJASy2d1+E5LbMuc/9/UxIM80M57WustBT8jNtMkfUXVdziDfpIghjD9cwJd"
    b"bQhftzhlbO1oi3JO8HIvUnN/ZXILW8qwFnCY6v/OKTZF+zwugvVX5Tcke0sDmsNz8rflkS2IKXxonPKeGl5DT0Oyw00JwF2L"
    b"hUSvdfg3YC+u7w62C+YVB/wN/28A6Q5XZtiZ3FnwewSttxSPalFQpzcZYEolcJlEBAn8KjF0BV7TjcNfYGeMs0VxzOL7g/Q/"
    b"7H6qjy91lJz2WAYLO1bvImmoZxqUPNKOOz3YJboF8qNicZK3tvNr1Ty+NHWjUhwzmi6KQhed87so5rog3hls91LejWoUeHEG"
    b"EC8+Okmh3+EY/fuvJhFF/jWOI3GJvboNHl5io76GhhFO1A0nSyNTe8TAb4yAra99G+OdA59p1htW8jTHPEbIoLbOypYElRaE"
    b"gCyp86tGhnE3ObzADptAC/kkauzxR10NkvNoenpsYH0JBPZZFbT2aZ/9jkQ58ZLcQnJKQTwQ6Bk3umRXLpmEBOjY2o7yRyBr"
    b"YtoDW5a4rbxkJ8ORCnUfey6e4mp0VxoaQ1X/yoiP9rzUB2vwMPQvWF9V7Ds3QWkWfkTFJ4KlmJgRYJFkl/Gs3IIsHUiVuOyF"
    b"s5bJ67DXz5/8zxBt2yf7H58hZES4K9hWY72H+YwadIcL8tdeKhUVYhDH8SvCh4Lym93z8v0eySyZ2dvnbsuW5sIMNkE0tSb0"
    b"7DCG/IWY7Gi7za51pOrJbHjDTp7Ful70x0MbyBbGr53dBRl6yelV0DCXoni/vzF+I47hIzd0rZ9A/ggCH6vrQV//xyoksJ5D"
    b"JX91UlVwmjk4T6RYeHXygOjmGpJUb8vm6SAy3/Fl79io3Ql1ZfVhuVT89qq0TFDOfaOlrx/Di65CEwYEDDypF/9CcTDnDkUu"
    b"ijJSIpKdQzk91feQi36GGLk+5LXi+f01dypTd+XN2wlmHKHxX5wMWn1z3bwrcj/cZ55TbHj/aCBTo3MSOxA9YWaEn2ajCx1/"
    b"EydGMI4D1K3L68rHRz0hve0KlFEFE5WHp37fszL0d8DVUb6Ph5nQVpaZxTmgdpHglu77rkLnPJQy+iPAdtojww+BhSi3smPT"
    b"avSw2Za+KdOoTnaTvTnU27K1AKsoztKJdunTJyHQ8phGiYpC8tBpoIlyV/2MrNniTFjY5nArMTtPPy1Hj0eAgXNAPWbA7FSK"
    b"a7KV6GsypSDJ1+E04eVF4IjjUAYfuuHQbTvYVHvx19+ELCxia+JEHVQERZpvH390QxwCfWg9R3IEkv9se/0ld8einWfc3CC4"
    b"4QYx5zZ7MNT6UjJFpiMu0r9snINHmLwjpxycWLR5SL/L71JaQhF7RXKloV1RaJRiqPXRoAkL/NEaz02ofODYmdindevbJ3tm"
    b"XH2Gwlr4KzBfjLEBckwM5DFum6WjkB3Iq45Zg9ebHIC0vOCIQLe/iftouxWR/c8DUxxrW21oMr8CkxSO8oPqG5g1E2h9qJG5"
    b"BiuyjW+QyrhhS+gIrOREoEqhu6cub53zQr0EbFNtGCEaJrCWY5PM7ijJO/+4GM+9+zi3y+5Ib4XQCc8FqofNqhBMN2KY+L+h"
    b"DwHmHm+Bi1UhuwHSE8JjpEb9SkNktsFkypGaBlex6P/JkK7LwjTN5D7aoMHkqIyvq+Cd+9iaGCCFQq6XUOC3p1klUCyFR+56"
    b"Gx2D/Agx88GERq5+TkBmUBJuqfrqWeTYL9aMJm+cx6WH6ZIqnb3O/VoXtaNBiy50cRF/TG0chgPvUyBpLuf2a/cytpp0EGW4"
    b"hpL1+c2FXHCPZcj6bdj3wcs66TfaF7TKDrOAXlnOSKcDAFffRZALHUxbFgYKHX643tSzjlh2LUpKu5zdX1Smhg5qrHGseIXX"
    b"xNXCiBzlqHhJSCYBqlSPZUaYYaJmaRteU8NZmUqB2+nhFEDIVJGxa3Pw7eiHEN5yxDm1ArBo6rVVA0dV2uBXy3z83c9Rzn+Y"
    b"WYz/kEaJgyzr2HiHWUbW9Is6x71Oa43TbqoLVVaaRZx2UBuSoHkEcNhHn0RGMPCpDR0xzMMYNE9i8UD0ORbPnPagW/+fh1Hz"
    b"rJL1YAMxXG2JXOVfs1GUPw56R06ciDPnbAK7gJuCKmaruEAWnAeFTqIj/fe3pWgeoAQdf5Da4v6tu70BU0BAmeulHz8gU82c"
    b"UKZZVN5jllLbJkp0x7bOrQDTvPM7djxYWu8+b9RneOUksrm6t+709sm+zTATGoHxSWdNbapXn2yISki+c0S3n1XTblY0FGP+"
    b"QT6yjdMnA5KZ55wCKzTjPfjihkCW3o0vUMoRRI6C5VWEBQs2ErLoTghrUX59z8Yz7FzeYvSWeKQFxTNsw+0190h4UaUsPhZn"
    b"pASCKYY21FjPn8HvlvsDJjYJWMaU7JoWyjJsfeC9qETvVHHpsKLoQJiyg/VlqaSFbrUtHo7hkPZGFm8H8KUEdvx+t5BCiZak"
    b"HBHnxt7UoadurfNhZTKQT7OuMxv3EW5pElZS//FwTvnxVyai2utRjDZetJThsLiyXjb04djwgkblurrUgJumhyz5d/XBlcSb"
    b"TkP8Pyi9+Lm1oyt7eK3eWgQe5e9ZXUPswbHPW9mAgzKB5Hq+hERxqWfHTwgu8wTEPNquHphri5lHD1l75xClJZ1UbXGYnN/l"
    b"7Zhs9nND6o8K16T5jadGS78kVMYNsaENitW/6MgyJW3G/msPRDnAA0CkbUWf+mrvrvyAef63o/n990uGIfU3kComxMYzbRle"
    b"q79nxKGim53Lpn9IS9sZgiTLBRdZpubVrBJCUYfZ0f5BY+MYq1nogPgCotbdk1GGenxcHr9EVZivswqHSsrCXrns+DlchKZi"
    b"ODJhm7/yY3R2b/IlFVjk0u7RvrJkfCn3UkDy2XARGE5E67NZoCEDF76iMWTnheji4VQmiMFGEjDxmryPT+AADfMRqNncA4E/"
    b"5FAVCu8GOpL8dp9EF+C5fMziqcW1xAms6J+sop6oD1VxCQeZz93PBmzO6g+w/L7RWbPNPWz3OCYFTsPecnOCCvglnLy0fV2e"
    b"gUjiXDN005yQTZWWatKSz1whpGvQIat8fhkCQQftHRUD8SK4Fd4zs6338rSttuQXS28tKno5bcalE2ISsqYrMaho51w7GPD5"
    b"SjLQC/QScqCS1B2iZz8eXXDQIP8fpdmJUB0hgjgA4OsEOAjjDLKpA8bLv9TCvVhWQEKIceBD5u/NoqWYkcRGtQR+1lEoJE5r"
    b"7fRra8ULYkRhenK/SVdB63jgeLZ+gMqAshaBv8UsqnJp8QqcqpUD3Y2L4aVDFdDVEwg9+BxHn4BuwKz1vR3/G6esNJAEOkmh"
    b"bMJ4Y+YRP9OjnGiyrwp+7j6KB8eaKQmGOfUgxn08QrhKCYblNLEKf7XRftQALcUWwRMixIQZjhQjabAc84IurJFQlnkT8vsX"
    b"EOcHngrN+xXt6zigf/kbgsMYG/kYxu6sXKd05/WaYrtB9/gqbJ+nICn4rhjVge7gvi8jvomdzLdljU2LWvab2/jCi8rJ9Lv+"
    b"SjphNJqbPv2Mtb1py4qkREx6uVL3J5IZZMhYc3VrXqR5P18n8W1fOThAKuLf7q4M3Yj2zjav5F9cfBDqS25YMQEv9oMK3CCE"
    b"5DKrZADPnxTkd8pRrIDen8aFa8vynGiv1OHs8yA6us2/f4YlXZKENxZzpleDbUam2DtQ89C5Iru3+R4r8qTLD94Eb9qa7AtX"
    b"P2RjHdy0O678c+CBy7axTCkofC3788529NApW3ZqXrmqi1tDVquOUTSXQ6y7uEVqx7t2dWRLec0i2/oWz98hLXM/guEmGYHX"
    b"ZX/wAMmri28kDypVuMDRIE/3Mx7rJ50HLqZMhjUXaS+DiMU86GA0OWPdBPvtuFupX38HFvgRTbs74IMhKXJflVu0CwIStmSb"
    b"YFn3p1kVR/HtnnoisCZ8Egk6VSaQBmBOQfLkQHUQLJTBFpCnPaN+M9hy8gAdS5ugi7NERj/8Cgo6i6yHzf6YukaV4Jh+dfXk"
    b"eeGakXIsgaPoaUc4xnYg0Tbh9/3QOJIuEN3a3nkqOgC6blTxZyerUNTO8CMuG6qV1vBB5+QYg9KW4lsaVddlVdfbfU2NzofA"
    b"4/w4wHMTn0lfhCWFGTGnAXl385IvRc8qouuPABQJi/eTV168bV4XzeLruxnhagJcJl8Wd6EVYo76Lr6yFLu+VBMMm6AItlmX"
    b"vWunsjlMbryhb2PucuSjtENUoW3wYG/ARRRFSdoD9GvkEeGQrvTjvda/u7hMpaSDv8KSYJDJqC51KciWxDhHdoUP5OfXklvT"
    b"h26dQGyyfxZE+hvrFa3Zogjk9cksBCleP1gB4XL8xaSG1/FJT4InGdTttXhPJfoWmEM2GHEjAjoNmsfesT4lwI/LSZWD9eK+"
    b"bVqrKGWS68eYmC8fEIlG7bKQs+R6EAdWbVe7f5EFgBkTUeOrVPMhU9+qEzTq/o3+dYTj8siexT8k91rgGIQI4dT8JhAdjgrL"
    b"9zcpnrbPlMyjFdB5EaIL1nu0a35nhmNtj901K7/VFfO8+y0iqIT9FeCIP+BD3PaAbhC5Pz0jMb969Kl6k1D38h1h2Ag8rRHW"
    b"CQVHb6hV278dq7lMqHe6sobHsmYQ3A+AA0SC9Ft399zmHRfUNnts+nYQgL9ypQdRl/g8MTEM+GLV2tMk9HrDWyfPdoMmCZ3z"
    b"lcFZJusTRGgSbXjmMuAYOoyLdJVFQVVLNEcsGVkmTSLxM8nRbptRBmBEFKmXo37xXnsIxDALFQiY7gM5HQ/er0T7pk7Z6Ilt"
    b"KhMjc99bN0JFufLIfepR+sTPgWJQsdLrigdbonUG50ZSe9vun03BIEO5qnz3etnodTS6Q+XAdYGuZKSBnuM4orEEioxHmcyF"
    b"pqS4hEZsUpKZagzXi5bG96pHYh8g2DsY5kNZ8sAAcPW/gfR2d5PPzVJUvUfUgKrOi8jrbHToi3KwODQIdyPva69Jhdy+A9os"
    b"CHzxMEEhguPtenD6KTXnt9iCiO15TI4Ww0tUoYBSrDd5DEr5nn07zF/epdV+OY7MyJU/okYjN4FnZiKhOsefpYKg3RGQsNcH"
    b"rzEforKpbG5+Kv1V4p4ZyiBm+9SGN3NlBHyo5V4fZXvfvjnuXjwaxv1chH+1atP8QPeMJ+vU8iBvvS8YlEW//QmpP7azKjt+"
    b"KtAFhCYly5RWiamxmPTkmyI08v9dVHZzU5NwEnGarGH4BvhXzhRCNnRupHkG+muxZM95sKN1ir0N11pJlNjM2ZlRCGq2hAoe"
    b"eFg8supjLRaCsem0DnHrwRQbeyyPRrKktGDVkPtqKaAwUTE4xsOZkrR66lovzg6fGRn26XNRzeBWHjciRO9FmcfOofmyd7bY"
    b"R4sB8KcCSvBKirdpQ5/zqWAZsHwl862RpUtWYUW77W3qfWCqaYML+7BumV8aoPZfDkDK2fFg+52p7zYzuxM6p+bzAoVA2+hC"
    b"rgtt6gNMbx5J2ZYn7262cnBmIAkSSDg0zr1qluPlZ46eUnafgYPTUzrhlERTYFM6Gjefb72YaJXKh68mAhOhStzwibjtEQLy"
    b"/tsUR6lNBnsEESZbcsU9yQTfirlnuQUc0E3xC+LZS3/Hd4wyOiuULHqEoo/2aYrVUD090l/w0+oDtirD8pS5XgfaSCzfALvj"
    b"3HZBTiJhMbX0h+H1cJSYNPTJ0/2UNIAhISmy9FEqyQHRpag2zkDfm6K9crf4bkwj/fuabStjqpZkjFOmUx+d5WLN5eawwv1b"
    b"nZoW9CFaLBMxlvHrHpVNM2PJvSKqYLaFHi6XZVulsC/v+FYcTZt+74OIRmdbUgtp7sctiLKqtIOyCL0O2aFiDx6POYU1lRN/"
    b"+zb9uFhjIx8C7G7olAZgn0DJ6cPIEc7X7i/VPeDxshmRoKY4NdXYGGiB6Gh4U/SmdFrl1G80+d/Af8fDikbXUaCJ7KFqMQqv"
    b"O0QiN8og96xgIx+kgDAsIeSlGCsBkKoIC+FdoWHuiSC5kUJrByyT5rgMheM4UjZ3cgU/JlyiA1i8jDxvv3QmHcJuq38XwrDG"
    b"q3V51lg4YcBCQcjwvhccaEaWmTvcBOthFNUr+VyYi/CLN8cVzsICapPF/ocGBYng3MKzCqH0ECCRBlO3h/JXd1ka2bUT7/Dh"
    b"If7h0bBUuQAYUgBRPDmvO48FGKhwbT9LKYycJHSb+WGrfrcVBHooYIxEkWnngKJjH0nE6J4iYieFL7yZrpOH13Jx+q9hJOwC"
    b"3a1KyhnZ/V12cEnOKDcD6+nHB9MehNY7yK5DDbkYIckW0U+FCECB+BxTcwDSuR0zCSxPUEpuvLDnapqJJi1cxt0Jggy4Zxvu"
    b"HQju3iCoJ0MlNAJeXM4tPnXR7OQ9uV6yutkBaEeyTNM/0vbucBW2hfbDy261VAp18ndzgsOlq/7C+QpOBm98gsdgKXZnjPrb"
    b"pxHSUEJeJ5AE0pvq8FW9Um+En71WaPB3UE1WKFXXmr708OSJKyoGbuFJBUV7a+isdvMq9hjruZn9FHVAwWTVxDQC15fau91w"
    b"5N8y17redDPZNQELl8GRU/DETc5QnSTjsaxzEcvCTCOF0IUSC4OX1kNoHmtmPgNhZXNe4CLsRzTETDw5TGbiaTmlckTzQJj+"
    b"wnshSvC8YdyRK4Pmtg2xvIUDw5SZdFWwBMc8FMD2jOF/QxAX9NUyxgL/cnMWq8zKHUTDgv9QMdxlZGhDFvRtu4ZAEskmeiEt"
    b"8xZTcgS0Nz0GmozKs+efqQ6viY1TEA4iuwn8sL5W+/UUcD+kmtVS8js5fOTBD7oYfebNu1DtokzE3VdkFWnJeVTycU4uwTLc"
    b"Sjn1+DpXtOLabMoDEt/0tKDVILJl/cPsv4FoVZ3xIy2Cb92axL5oc42+WBbZKVGfKQxYKHhzsVM/EjZjUK24ldPrdq/PH9Ql"
    b"SrQtPs1zFy8ssTJXUiEmH+6CG3dZw7rWjKktRS10pBEARg9Ytz1oWtmja43Sy00b+VaUhZHDPxvySdGi3iM9F3iSa5LyDRxa"
    b"DXkpY7HctlIoKswnJgTBEUXT+vguykr1CGtl9z4R4lR5V3YgVCi3WpbS+mzKIB5TqzpoJICK35WW4ahn6FJ9oyxZqmE6ZzNg"
    b"9vGbk6/dfW910el5TyP6+dIARSEXBnOwGT4n7riFfuyVkxWQw3M7R3dfhvx064TlhfD9ptaMNkYqQnJNfz22hhdcHu6VXgii"
    b"tXx+ycaCEXD/bLMifwLdxSdz3V45XlefVURtYZ4R/pdK6FqI/vXBPlnarmjfXUwhDvBzLYsRxRGA0qQ3pyS4FknVmXxnmDCk"
    b"7aLe8JsvzaXiDyw4dZTFnx2ahgWkJ2J6eI9dioJok572aOHyjaS2neasyZ/qV7zsdLuY8BunzjlbMucWktOBPeUUGE5DuwfO"
    b"qSi9YJYyg9CFiTpPGTt194JevS5CI4iNOvGBpA5wPJfvvxEDKd17Jnxbd75MNeZlAvfWRBZUwMRAeqb+7br6UVyHirgVPE2l"
    b"lozHoVkEURQj5howJCiSJA0V5Vb1hEoXe3ePtvQVuxDII6K6YJCO4lDukY3QgOGb35h/03tPSmz8Q56l1PuBzS19YDDNXOKp"
    b"F+oL8mq7Afsk/81/KhYCSiCAprF/OwRf3j8ndLJonTCANJxS3/CQuZ1ZflFNK8LthxgOipZz4F018DbBTyum4031JHJWCm2F"
    b"y4s2ar9EiJYAy8XiNhE9nCV7cyKjekiCK7Hf+DNraWWMAsPWWGLt40Ur36efyydX8zonGH1IiR0dv17f4ta4AhHwlWaWcDkQ"
    b"tgsQlBuVv1pzYaWm+U+6KFg8NmFy6Ms9BMlUS0OncpuHzPXcrvemoSM5JVIqrUd0TYPdp1yYL//4jr9WgnFK1KAw9OxV/bg+"
    b"/oZzaDTUKU04jkjPs+CJDyLuf8UOp58uRGSS/ngjiCdxRmZAJN8SoKDklQMgdEwE66NV71Mux7llXCXwjzn1RB4DnyuGKydq"
    b"izFQVdT30XyufJj4qaR2sC0rf8iysGc4D2MqKH2opY+q6JYS+hAQNRG8Hk0GBER2MrO+Pkp2thU2nBhMzCEP+b6OM5X0RS/c"
    b"FCQ6O1oGh0CfZwFQ5Z6UZmGh2MWJo0y3EHGn+Vvk2XwZ3TUFhjYtOb0W7EaSzQZ8mBenOAtv2jQhfRHxEiLTzkLGBkHNtGE/"
    b"jVI2gmEPgz6PkXyhZijtaHr8CxjI6+Hyiwt3LX55qCK7EcgjDHuZ9ogBxQPIof3LXnAN09HoJNZE7MRyb4swOf+2YfMLFc1/"
    b"UifF8VRcmGTPbY/1ul+CmWW4azUv9nu1phA+PVtzeQ0oUVC0BwIxkuZpvNTE3Xe7z2vUTbzKXt5Wq3fUayPfiAk2gCOZ83n2"
    b"IKWAJh2vEmaycyRqOzQPTchqUvkwf7bRbOzTT6tC04OVI23rV36q7Us6+je4qgXwSiefTMaCjnZ6jxHwPz189SHdhodaO5no"
    b"CxBVu5nS4tdUDnDtJ669OWIZj6A0mE9f0lYpDxgm/qvA6JhL7SwAC4WZtFn3Y0mm0eSjBdbOsJFAHVk/mAyt0OUPcVBjI44n"
    b"BMBEuFS1HQtsf4b8S9Pv++hM4CpVZbyeGSsmpiqFrqgVRH4AEBnvUVGffFqWCDiNEe3h3I6lIuQdH1KpCt3r03zub5HCcbV3"
    b"0yNqvE3Tx8YeHzXY61DjdQYNvX5ElcmjaAvz6C6PKoqOu/fP104JoCCvKzuCvL/mzROHmYTdr2O1KvJQvjmrreaOFelIz/iI"
    b"0gIbYqVKMK2zptXSk6yf+DruVbdt6naKeL15sdkCXc3EXJYq67MCXcbToGZBiKKpyooxkncjanfYoBujfYUAZ8gKlRCl0NDO"
    b"Yvr61zsh7m8mgdrZPj1EOh9MkOjloU46HfxLbm2yK/uepavUj9H4+DKwzbyPUsSuB0jIUBFvzfjmb+XBmjAgyqD8mqwrKNLN"
    b"vlFRd6wE/R2Rm5GomieMUDDU0LFB3oMB5KYBS0AhOOZb6XkW9r+8C8qhotF72R3eddmrxp0p3Hcz3hPNiaqhz9KLBzMQTXk/"
    b"cBflK7Kqtv3URDtMYtVoWVOhZn2byv09L1iaNZvxcGa37EbG6rwcLR1kRl47rGbz0U1YgGBvIK4EDTYBS/jxfyMVbgzlA7QV"
    b"EptvFiyBKrrc1NZWlhlYZWLD1WJkvfAoCEizLcT/CVo5ZBgWN3QRgYcY+avVYi7DdX762+3fsURcQlV1MUcWqjkrCze3dYyG"
    b"gF6wNqY3fK2xGbkNPZWBC1zMel9ysyfnks/Xn2lzJeYVXKf7Bnd3CJq7OkqrEeMRswtOVuzmqmMpZw5pSOFZsaQQDaT0RvwL"
    b"yE2WHTB6+XpUmW4vDtHJ/3YK9qZYhqxLWIQy7LNYflKMoQVTFnVN11qoMsFEkLX4e43GKFwq4yWE/sbFXkWj9hqF+le8Y4CN"
    b"IfhCZmaB1hs030JadNxH1mAfWAi9tRe3nhRzfcKRPxckse3lLnUz96MOyg2Bo0evKyvK3Q2Y0pl3AlRFZxSrFed5E9eIAz6W"
    b"fuW9pcSv/SveXyBDQZ2Xb/6G922OsCT1C7HPDi4TKjIptgx/6ImWuxlWS+BmvuWfAxiEgeM1n1225EMDOrsFE7AinckGR2s9"
    b"WLnsm4cXVI9A4UgGLAQ95ouMATHu7K/al2ceEZ4YU2GighP89mJSnAMIokptOa5QlTd+mAb9G+06XDnPmzbv2XhJeDdnHrl0"
    b"Gab7eHT9iu+/p5qdI/2FdOf3LLnCFRBzYX0qSOmZXTt0pqcvoVOZ9H6vmjWbg17OlszLdojeehXM4+6SwBbrQ/0EzC4t+7yL"
    b"sezqxHmSbeIMR46XK4Dwn7YR9IddPhKSZ3o/HeLqc82c0HOzg4w6mf7dDMP/Filhv7QlCUJDVZ9w6We8qXTU23Zz0B4X1LSx"
    b"l6qjexpx7nu1lgjsPHPXOS7jGJ6KITOZIeGAtSXOpTQ+YalG36GwSLrAg2CPaRLvXG9IfopUEIIvEF89bZaJYhai8pr6x21x"
    b"pf3D42Je9GGqsnH87HpHdW8GwTp+1INduxOIyoCQ9yUJBXYbYzAZBZ8d/KLXn8dzLKoRp4/XzAVyKoKARRvXTgWcks8Mzdw6"
    b"CZWX9SXHFffXSsAX/1PBVt2wKzMAbwHErbOHNii2TRl3ZrXdVvj2UEy8CpQV/RcS0En2r+9h48LNDxM/4QZlidn7MKuTCo9Y"
    b"7msLrul2LhCVx4BTr1TutQF25sdGPfjiuw61FcZchodgjllFGNxdpMX5pFKPfggH47VWYHBhe02aoPP/5JEts+aEZBkjatfD"
    b"EO1SV+rQ9zCbS0GAKFbcFh7yilC4RiflL9Z4HP+rhwANOrOBugjflW8UycaLJ/4WGl4CqxqgewKKCS9Q/EncFBdel0pGDMxp"
    b"r7xYBr/VMkkWGgiUAftSLD1lfrt0Soay59tHUONTa0IxEzgoiTNLk8sOwbrVVU3lm6xGefiGlj4d3o95fSd2k5X86H/TbiXA"
    b"L+OfWSfunsimWpasuSYVUHCxeiUjo0IYTqigT4TV+/4FpfQXHQogNwb2zR0VSVghPuer92K6aimLXaRIl0Kdtfe5KGXti9IN"
    b"do152JtIgl9YWftuDOpwtx4xyfa6hFu9zUp9mG1yRynx+rfzxvr5jVG4SJS65wUR2ZwDpnJto26Su9r6buSdOQTMTQn3uiFe"
    b"y+qSbIkrBFWQglcyP2afZ0cpK/D7x3zMblciRKVN/fVFQOFqnwAXN+1Cd2Ad/UOm4qd9pI6YriGbfofrmpZ3jDKtpVROYrBp"
    b"2Sij4Uhb9amyzLVqqxztNUQXI7KblZRcpxOqxnP+cmizDikIq171MVRUmWwIOzR/EOY7INL04Rsv98d2wZxWBWOz+UtpwiOg"
    b"TFpDCol6G2h1Ly6ll4I/2GeotVdhiLpmfwEBkU0COkXMT4rfC2YlTU8EEAiWLUZ3fwYgnVwVvXgwaVNiQ2qS8zVy7mSPic4F"
    b"vjsvnbnlEck53gWIkPFOaqvw+aOp2eSaAeFEKhiGqfOBn5Wtf0lu76KRqFBDt/qdmlpoSjgn2mqJ66Qg4wJZuQHsg+KflAQ4"
    b"UBGUAKFR5zaXQhJWcaQdL3Xb7XZXLhI+EkCUWpALYym6UYsXthpnzzhBODDzO8CDYYvq0xDMgBGmg9UZY/0yrohvH3VFnVfN"
    b"O0VLks3C09qbiRhWmWvgfTU7xLs72svkeaaanVT9ASERKmxOF5mJ1LM7vZi35jwmO8BdXqawmBHn2fkxroU+rCc38YM0n5P6"
    b"rHuSgPPiFwOvpx1psnh//ximI9I1h7SAZBA2cB49idpx8EU8HieG6g4PAHtd3U9Y6sA6W4Y/un8Pi9lyy6lWcR9BZwQHY+SB"
    b"FE77PQn3gMh2AFFJ8ylLDKa3XhLKcxe2lmoG/qlpVx8qDBmt37LuQoquO70/fVTy15xoMO9jNVlh1QI5Fx7/6P0nm6wnRkn6"
    b"zKiLPKrDRo4DQFStn3mD3+heT24GX847xpmuLQgaOkxL7qQIXpE0Q8blGANy4nzQAmafCGJ4rWUoBqvxaDqG7c2Q9Re4EPqX"
    b"bk1b17p4kYiPmIM+hvQu58ornCFDe91Hdv2/qDXU8CiGz/COIT+Out8hnSs5/MrzvPDBgdHaIa5AKVbKm44Ds+BC/O56GRzo"
    b"trXSRrk2dOjFCzcYoNeFTLq/IZSgUYeJDg6wRkMUBq+ZQAq1O8LwExyf9+ZSU5A9dbQZfhFw/Fu4EJ97S5Ia25mNTPzB/XcW"
    b"0x+UEA50D5pW1IWxIL2+i/wJvbv102pGncnoBWfTzOJf6xKgJKwBuTlOkoNdp+ez0vvx6nmpb7rorhqDWcgL0ip69F7Ty3ug"
    b"/y780L/PB9cL7DRUt6PxtBjvFPt54Yo6pukTKSChO+oO5JuujpJh9CnY1lZ30vNBbBUrkNLhUoxcu1qSkRd/3CGLWEJWctn1"
    b"/SwVGIUXOb9XnYQhtZmeHQXdLGIMbSrlpPDrRD3+w3QUVUudWFzoA7lD48ec8Di9eYqU60hcUgCYC9/iwakc2SiNr8sz65It"
    b"YODRRyO9ckG2mNJKrITKGSaauU3n2H89EzFQZpgir9/UtBC5mQxiutcCOClSU9eP5ePzaJFuVXYI2Mm6htWXcEZFx/JJRPL2"
    b"Bu+puAwzot0oiTycq8o//XUFtfBLkrBV0cAY4XzpHIoWxaryMvWWJMwR3nZc+KfYDqq6/hPa9X9rVuu+hfuKpqDHKe79Nzil"
    b"pVDQjQY3XJgUM4e2b8GfxMB3iW9Dr0EQq8xQKwZaZny1cVZByVfQGuZSeBD0ROdBfU4JERYfiTdWMOscLmqT38igMFcbO04L"
    b"7DR1Duk1GD8PWJ+R4EHu4g+SGafiv8bRj8RWceOnC5t3hvaDUpRALBtr7vfdaMbePiWLKKrLSCa4FQIkw1iStloICB1QwC7Y"
    b"UDjUUSc0HfaDbJLvldjcxFOFyJpWNgYjInQX1yyVkeSE3LpWtL3izzW1trw4VhhV5hUIESaAsTAS8iyKzeKB98LOFFXesopd"
    b"vtOm2Gbp12BgEMJp5rJo5NW4SQusi0NlgkhSriRYyo1xtDHNprDGf7PLHOEUUiI0B5UJpYqQZFoNGOJxyQ26caL1oVDLpc6I"
    b"Cz4w4ghXUQNjRpgXP0hxXiWNYQ8SDT7qcYGQVh3LqHw6Ni0+4Efg3ii80kNotb/88sDgTVKB1irOfkyc9xL2fNiagFhMkuIU"
    b"VpSsRi2+WwiUR33Y1ErcLzXVhakhcnElWYkIISfjWZq95BFQ2M6wkG8CKBM9OJ8I8BemG35p1laXGjn0+cha7Vd32J3pqCDR"
    b"ucHPrn7f/3ZDwA9h2CrmpNZdOy4t8LO3v8OJKgKC4Pp1WP2sR8vuzzgMewzvbShX5IRf4MTSu/67QUdGwJKO7Cuwy7aYKHb3"
    b"qjyiM+aPY209q/WF4OePY6UnQd9cVtMyNoVtUdVZigTzeKwQ8a8Sq27PEoDftzX/TC3SFT87OnjjSAxDed5/kBedX5gjrnS0"
    b"8VtkLAS8HKqmiJbh0QzB80L6a70da7Q2vcH3dWZrBsxsWa6t5ZtMotMKR6gZyDVfZhjFOWv65cxST6V539W6mM6bprvAe9Cp"
    b"gvBCZ8HHW789AxqyIQn2h1m7q2eFbI4fKDjGIm/RkdtIRi7yNp/Qtw4zrud1XBq7UDnXLie+2wTjycAaRLukaRc0mIeg6K7B"
    b"nC3eQY9flk3qDyXFae3D/I5S+oLOPQ+7doyisuQhpEY6iso3uk+aF/TcnUrS8CqiJgl4EAabnUG7E2oS5GEbkf1smknqg9eN"
    b"Jnj18UuSwD691DdltddHGKjUf+domsvDsnro1vPjNE6KMejnKlY3BLwlNchpi6T+xDLDqBki8GGEHX5WBN4oGLbQrvP6X+fq"
    b"on9vXjHqsFT/o+0VZ4YZoNw14TP05xKBE7thlptU+vjfaICCL/UVJVY4H7EMzx3a6gQZ3ZN6hPwEUrDRokGXFWNlAaA5nQej"
    b"pWa4ujxd6bnEgW9x1NXrTiJJBB0SMYq8tvOIkkW0n23BuM8ikxOR2uOcVJnd+IWDt44pIOfLj2+xYxgt3XGIwA/bofRs+Jdw"
    b"+gY1SJ7IQ4W+z5MFKbZxpCY1kF/Ds7YmSxlhN4IFFScv6cH4fVtT7SAj8aXPZdadYhNtU5C6KebwpjAPnajDSvoGkvbB43Zz"
    b"JdYxQKY7DAhuDiTdl2rKiaP3GbkPdgq3bf26fUTNTsdqWKxEEKNOQBUgIzwtKvNUfaluNP8ByVBAD7kFEO1ZTvZS4xJBFPCY"
    b"eKfOYIoJRVEAtxX8utsUG2jOAwd8VQ85enfXYP/s62ETE+ngqiSFROcIGFr1Y3XwgNofinvQg6HGsyPEtGDb+XN86psz0AHi"
    b"Xx0pxGy/S7nPWOFIPmShPJPnsaJvJVMX+Uri9tAFMvSNVKlYj34aSG47yTmsVjr81AEsrZ/6M9zZMgAWa4d7t7ZVtV+xmIEF"
    b"vUhve+lUqs4I2MRRDOxfRk61cucrK3gc4Q0kCaJf3ojx5FV2OwSZTBuRW5tdqUxDzUrF/PWaRsF7nc0fbbcIKQY3EQjzEzcA"
    b"WFnGAIwi3NODbB4S6K0dKGMXO/g2QHfrRktGZNCr0tXz9/1LHO2tVSTKpVWogAicOe+IP8MY1fRIgl9Bt576aptKtOXaVmhp"
    b"z1oYSaCdM97yWttnQpXna/y8VMcdaES7RTRt8AR/Ra0U617vQFHUHHcS3PKXSwIgnDZ+ZUYb+Mk8wBvdT1xjz2qzizJqNS4s"
    b"H5NpXPH5v8EiUc5vd2u1IpZ8VssHcjDWjKtntaA+7Zgdcro1ZPG6Ax6m6eI9OhaZ5iX4GwYU7G2F4NLWZ5KsGM27okzBs+1e"
    b"IrcX8UFo5qTB0pCdZ9mPJhcXwcWmhwQL/aewz9rs7wck+0q1ykrkNpYaXrWM9pIv+tBloypW3y+kuGWnTfHA/KdZ0FpiK3fc"
    b"wdo3r5oHkuzxXBNTSlISNq4HPfF4bIdOWqMDFnTb8AvvbxnurHUsbbTlD24cpKfmjTSBVhm3U5xdSJbAGUcu4PMmXmvy3Ia3"
    b"uAYQYJ2avNkW/7Rz+uULl8P0NcapQSbfeeByd3NH/MW7WCFDX6lzm/kaC4NBztF2WOmJBweGySwB46zICnEdgK0N0wxdavfY"
    b"klWEdd3prdjwikOi9M5Yis0Daati7zppR/JtOT1qMHgClDEivuixPBDOJs5Q8SDpDV8howbBux1fHq4gye5EQnon9ilrVvaa"
    b"MlxzX3Wq8kYYIcw/eGvPxdENx/mP4JV9y1c3mVMnOlh58lPa6+1HlLlqHpNZTJEtpZFNRWTQt3xRPS0xZSVszIUau3WaI7h5"
    b"8YGVM0qdb3Z54qU8gLFGiHWiXJZSoEjTsGYLwNY2+6rUOoR248HQ8AZzQphKln6E8lq5R6UAY6pkyvfUTJ2cw0mI0k4OEEFi"
    b"xI7bppTbFQVsYGuDdHSyvpLFZOSx9Cukwk0Z6rQ+QyL8o+K20/4V25JmPF1z3s8ffsOoHr1oAom1Ich6999JhLpk+28o6e2G"
    b"CFIu3wqohihriuCr2wHEjzeLn7j95WLuTdCyRE3oqUJWnsP3pv79ZBq1+XIID2xMLXbNLh2gQP1K+CqZqwVPKzBINLtJqlqW"
    b"ViYptiu4Efd2mKjaePSf1Rf4hHL0mMS8nqYZdtWtXssodJFyEgTAG+f5T7+Mpkxvj4rBmpXS5mtp0lKPFlYrKszlDO4LWEGO"
    b"ukVoKKkz55tF3dnbSihcFDSqPckVhBgiX6y5N0cfYdY+maDUCoLFKmnxHQtUZ4jWke7sLnLLjCSdPgApdTRAaVyHn1Vnz27I"
    b"mdnkvI+7iu0GTNjeRQfS7c3Ros05YEpO4QArS7FsoKW7sPEwi4WHWpZUntV0L7ha4/qDZJHfdqWOJwkIAa5hT7mTQ/IlPoph"
    b"O4Z/WJCtfk17sCZFmXIurBI2lQIQkA07TTDYVcFohDO94glgtgCTpF6i+Zrm7nl0DJCgfR66VQ6iWlOxrtrscVviTLoYN1N/"
    b"Jz7Aa38awrmEFCxwYA2dmjh6QGzFsewLFfBj8PeV6IpzbcKrviFiB/elQaoZ61jT5HErajGYuHZY77qmJn6/1fz63h6WbXCD"
    b"QdcWt7iJpZLaxr1C+lk3tccHyi7eiPjSDkazFWpkBpEqn1AG0R4IZCUO69jU2M42+EIGB+0Gp4YwNfoEqCystOJf9wk6m6vk"
    b"KTvb+sz8XuOrBgYTLN+k/rokXlFjnp57g3uehfFBOsoAj8F4MNoajikqwdZMaJYeLCBXzoRODvD6e9VVT4ZG3ty9Smne6iwD"
    b"1JcX10PsZutI0qM7AfGMffF0PMwCwlPs/vSSe3veo7TFea6kAfsfLg5xrdxL8niF9VxAW6FPPT5o8NMo0kp1k/heDWMdkHva"
    b"FCRqrotRPlBTYgQ5bv2kqhgkZQy4dXOyBmbjGwLJekKimhLUaHR/cxO+9Lx2gCn2xiIG4GFKngwMtoO12cD8rbh8m9ND+J7e"
    b"ouIm94boNUmFrPANn8rON1h0IQxwmsZIuh4ih9yI9wUC1RlocRP+iPm1l8kOOfwUadxdKqgNbGlO8LbHPMOKFHDpvxdmgNtN"
    b"alzJ2/xzZRLAymbQ7biTGtMhtJZdrCpjAsY1ieqpAftYl87lLGdZIo0K3SKEIbkbwMeiwSmH8tMeEi7KiGZjFgWMj7URhtS1"
    b"iR3+LEb7Ts7OEoaRkbtJr7MLKkxQWYPcA7iol1tEcTbfQqx6D+//rsmlQ60J0mOiMTIEQqy4RAtt8ODEtjshC24yNBo5TFmM"
    b"4hU0QDxodvOvl35QxJ8iOqk+vaaBFcQrLXpf9RH791ooSipzErZ/1g6MewOCq5kCbjASnu3kQIVEh7A+xEDXFN7luMTyOuyl"
    b"41F6WDSZtaQybC1kWIpcNCDpaaMY31gFOT5/lZZ0edpyTxM3vsWoMy7QVY21wcjTwNbbL5ST3f9DNRzJelMO0cHnMCfS7YhX"
    b"sSUzmmB6dyLcinSVx0mwpnRNJ+BRjGP98AY/FBCeInJR7s28oB4Cpa7tOsYa8alG4KsdnTs42h6tS5WQyNOZ3A/o5WdHVHoZ"
    b"teXwQS2r3ZzhjsBJ2YREK/D1w/oYQ/CnrSddgq/wH0VO22qjQbDenpAf7CEyRMsT9i8zWqxvf62d5xK88s69MYREK/DoEoaw"
    b"on8IiQ7eGhy+H1ne1+bO5P6X1VvY0KogXs69XFtBgj7ThuCRh6qzlpelZRno3wGlAlVx5OkJx9o52d6mz4jcB2aaTbfHU9Ec"
    b"3xc1cUxYd0kIEJPc02P4fsrP8dcUtE8hJNgmWyNt1m1A3t+cXbIgN6SJCJJ+HflqgXXCZ8kO2wPTEX5eSUUzxaFwsowrxM++"
    b"hPfmWAzhOqBJLY+7N+YbwnlB/5wqptaDnvLJ6WkulMgs2qLu5TPhq4yLvIgJKu8AwXoEt5PCLKKqXBucjngjK3rCFXJ97lBt"
    b"EaXgf0LPfDkmGaBt4FsWfiNZNWH/Mg4JyNToNLELIsHLq5LsvsOXi2xTXE9BEfqbnoWrBq485FG/TCVRugQVeICTLa6w1dpH"
    b"SMm2TDr3jclO0TpjZFBozuLFtjhJfv3F4K7bircSQvToxtWVEhv1mZi4k55axPZwG1DCRauOcxILlQ9HHPnZjOdwvjurXBiY"
    b"5PbZOEvGl6ECTz4h5Rbbhoz3KoiXId2LJCtSJE0eAAUPPijESzx9Id25oD+f5F3l6aq3N2XPN3RD/SP60u5DbB+rbljkbf3q"
    b"w1qvfDOlOR1+dGT67ckjb9GklD5QT/Krnhd3sJWHNPetwYTM1dQfxvPkyFJg03YmSlhtXaZkz0/Ikdt1nxlspBEFBNJpeHAK"
    b"UianXRxLYMpxyGC6t+dSDwhhwqdDnX7b9gwUf7Tj+voA6FrnToEXu6HiJWHJHZkEIWGrRqGMI8PbKaceDT9xmgIZOKSYwbQu"
    b"zKMNBb7Twv1cN+FPRVHKQ0krp8qe2yvYu1v9rwvRwF7Z+3tXajz424AVk60O8Za4uMRMg2c661hGEdOjYAw610gUJPrsdmAT"
    b"hwTftLRFQcBp6caL9NaivIAkStNpH2yNf8alF35QyDejnUdSsg/ebr0+8pgU5Wztz7zyhTd2pBiCLrg9PV2snGwVmBxsKlfi"
    b"FHmz+QCbaqCDaGyF3C86NjaecrsDFhV5FiOyKYbznpCfC++XSX83AhygOSOc8FSb108NWJ5HzWuhVDexUBXFoW1ZiCmcpmoS"
    b"cilVli9upJOtKlBmpP9vyH79Zt3poTDXx6417a11CLYdg04XCtRpQu2qyA6guT880HFqOSPOxjrjg78mK7zo+GBpZkCI2vDF"
    b"dB8Rsc54vz9M4eUcMjW0EAaDACS/sqk821PB1nEOlC7/6vFNhKvZOI/FKEgQsJYQTBDNTSR7H7ikFqSwiI00UPlnLCxyv/xh"
    b"TC8Dq3lRj8+b9cFGIj57/wLH9p93opthrGsVQ0YAWtrfYFQiZm9TOO8uN0WnAVkUrYJAH13M4yLUdRa2xyf2mt7w4/bN2H/R"
    b"caSu0y/wDPKgpjF62oVQ4JuP1z8wOnlJAoQAIpWv5hdiz5Nvddl2Q0VyQBTGtD3DA4FaOA1514TILUiK2VA2gZfe5nLpw52r"
    b"aEbJvV45ufZBsRrFV9Rv7Uq1UXrvL50YbZAZYG3IY1/VdGajj9xgF5+OODf6T/7CaXgwTKj/opv3yU8ghezTFwk5fwSDDDfz"
    b"Kw2REgzEKCCemeWlNbiKclGv04vEzJvhQRXm+FdYYJk4pDyOS8hDYYKCrq34itzgDniCUDTVHU/bZKfEbJjVUZ6u79HmuF+p"
    b"iLOZka6q+Ab1+GO50CEzGbAnPFu6vqLtY/isS5h0WSX/BQn3KPX1V4ATBdjE6Ipbk6cKbHOCHowit5+jv+x75bMoUjO7uNQ+"
    b"n3qEK/dyCzik5ESij/KhCZBC2Zgw7ae0dVoTn+MyIEXIRNbye0v0I2xvkeBmZDmTdB1e9YJkELeaKIqOrmRPsl58Y0XWEscz"
    b"2FRKWR5Pz8+GSd8R3c/dvqs12DYBKwJd9vV+miS544Pak6GQRbBZCeDCkwkbNWR/0EFagJVK+sOkxFy7BCBQvAvybB+oymzO"
    b"sLirlSoeyJzT5CPxwZchUr2RsAXRHk8w/rPsKk3Ai86aZp74PY/U7dXhN19O+WphxFeioHOUpjgFH0OrlJlqwLBfeeRoan4j"
    b"40WwND9z7ZE9seErq8zNtQlj7gBFMyQiPkT4IEouAzyIJ9bll2oRp5IDEy1ZFR1l0IZ3MOJ0zjelasY2vUnmA2SswtDQZsEY"
    b"GwOjb+fvwrQzfefy3tkV9V7+gsPSbk8i3Dh4MKGFWlX2hRhiaR+96TJbI/Cs6ZgWD5NIlxtdGrTmIsrcg/anM+8UIB876FCc"
    b"fj70UNEWsvgcSHM6dp+RUOIb3E6bT63XxQpTZeOIge0NtASJfSOkoE5M1S0cZCSytCUNhfJc9pdauVXBn3DFhLiLcJ8N5/94"
    b"rO9F7xHz6T9Shn9Bg+TmiOXK/gQLWTrZx15+GPOLVfcmr5mjzQmEZ+Hz4tT8TDU7eVLl+A9eHppbljHElXniShKxxQ8qwS08"
    b"zRnU2ivpUzlz1W76OvPogjP1vz3Ow2BWCwBouuN8FTO4R+SCW01muQDTYVAgTyANS9nRGDUIITNESfKzVE5hmPNwnKzHpiBJ"
    b"EaQ30OnQK88nF6dBP/CcVwxFlUtw3R7mySyc6QZqZ9vWC1sZg9ltiCYhMkVkh1+kWsVXvh6RiAJiKWOy8T4JPuLaTR4qcFLZ"
    b"fDHDG5+PvPi0oGfQq7eSuw+L1T/P0xeXI33cXHL/KDkJV8udt5kYNsQ1aLcWXIrYgWXdQqw4BoM/zB5FAX3QKT4oKnd9ng1f"
    b"Nx2c/spAkv4Kc/QBzC7vPTv66rPadQMNPagvV7lEQw2FiMalEy1kh8psR5PEjtpnMQMEDSfalgxdZ32fXSMLqVJJ3IgSlu6c"
    b"VX2Gy6mPt8uJDKNN0UUmIdvzDKEZlxTRoFu5vyXLTqApBDdMA+JoTkJ5eBq36E8M90BQuykscDxWXyZ42ci4rr0HSLJHSKFp"
    b"/JWfikU0v1QQZkwbmKr8naTyV05MZbv+vIn7Ug1CN+iH4CIYIHsNzIsFjzjuZyNjIRlHhmyVeFUdN1rIMK6uEhkt9UjQ/CA0"
    b"ZFc/W9/iE017hwGIf3ZSSg99wxE0jdnJj5Y01QyNx4KflXv2RuW3XNIVQAKVHRNe6od74dJmnrIGUlYrg40rQ47ss0GpBSHu"
    b"eA3x322yvuttZuhJiRoeMsehwxde3CRjHwV3iKLsh8GlqwqB9aQgnJqToB7iZblW+xB9pi7m7D1+gu0GJdgUqGLC0yemP7Vo"
    b"5mKUUGpA4dyKXs00prkDDSWcrQ2+vnYMUgAAADUgQ9qqoZBuAAHnowOVjQhgoQiWscRn+wIAAAAABFla"
)
q = exact_table(ENCODED)
g = q["ALIEN_UPPER_GAUGE_V3"]
choice = {"delta": CHANGE, "speed": 244709083731903178}

# Exact integer operators and two-sided current change.
def speed_of(s):return sum(z*n for z,n in zip(s,(1,2,3,4,5,6,7,8,1,2,3,4),strict=True))
base=q['shifts']+g['rim_pp']
assert speed_of(base)==244709030338783178
delta=choice['delta']
assert len(delta)==12 and all(type(x)is int and abs(x)<10**16 for x in delta)
vnew=speed_of(base)+speed_of(delta)
assert vnew==choice['speed'] and vnew>244709069338783178
coefficients=[u+v for u,v in zip(base,delta,strict=True)]
q['shifts']=coefficients[:8]
g['rim_pp']=coefficients[8:]
A,D,S,B=10**12,10**16,10**17,10**17
M=6*B*A*A*D
UNIT=S*B*B*A*A*D**4
MASK=q['masks']
assert MASK==[8,9,10,11,12,13,14,15,0,4,6] and q['depth']==5
assert (q['markScale'],q['siteScale'],q['scale'],g['M_J_scale'],g['rim_pp_scale'],g['rim_raw_scale'])==(A,B,S,2*S,S,S)
assert all(t==0 for row in g['W_phi']for t in row)
assert (q['bottom'],q['low'],q['high'],q['last'])==(-3,-4,4,8)
assert q['colors']==[2,3]and q['auxFlux']==list(range(7))
assert g['R_PP']==4 and g['R_AUX']==8 and g['D_A']==2 and g['CORE_DHS']==[-1,0,1]
assert len(q['shifts'])==8 and len(g['rim_pp'])==4
SITES=(-9,-6,-3,0,3,6,7,8,9,10,11,12,15,18)
AUX=tuple(3*t+k for t in range(-4,9) for k in range(3) if not k or t in q['auxFlux'])
RAW=tuple(q['rawSupport'])
assert RAW==tuple(sorted(set(range(3,21))|set(range(-18,28,3))))
assert q['rawMultiplier']==1
masks=range(11)
colors=range(3)
offsets=range(-2,3)
XA=tuple(product(range(-10,16),colors))
laws=tuple((x,u,a)for x in range(-10,16) for u in (masks if x!=15 else [0]) for a in colors)
plan=[(d,u,v)for d in range(21)for u in masks for v in masks if d or u<=v]
assert len(laws)==828 and len(plan)==2486
bias=q['bias']
P=q['steps']
def mark(a,i):
    return int(a<i)-i*int(a==i)
def vec(a,i):
    assert 0<i<3
    return A*mark(a,i)-bias[i]
def atom(t,a,i):
    k,r=divmod(i,3)
    if r==0:return A*int(k>=t)
    return vec(a,r)*int(k==t)
def p(i,j):
    t,c=divmod(i,3);u,a=divmod(j,3)
    return P[7+t-u][c][a] if abs(u-t)<=7 else 0
@cache(None)
def ext(z,a):
    t=z//3
    return sum(p(z,3*k)*A for k in range(max(t-7,0),t+8))+sum(p(z,c)*vec(a,c)for c in (1,2))
def add(t,i,j,x):t[i,j]+=x
def transpose(t,s=1):return {(j,i):s*x for (i,j),x in t.items()if x}
def clean(t):return dict(sorted((k,x)for k,x in t.items()if x))
def scaled(t,s):return {k:s*x for k,x in t.items()if s*x}
def accum(target,t,scale=1,a=0,b=0):
    for (i,j),x in t.items():
        target[i+a,j+b]+=scale*x
def productmat(t,u):
    s=defaultdict(list);z=defaultdict(int)
    for (a,b),q in u.items():s[a].append((b,q))
    for (a,c),v in t.items():
        for b,w in s[c]:z[a,b]+=v*w
    return clean(z)
def skew(t,x):
    r={}
    for (i,j),q in zip(t,x,strict=True):r[i,j],r[j,i]=q,-q
    return clean(r)
W=[];Y=[];Z=[]
for u in masks:
    w={(i,j):t-B*int(i==j and i%3==0 and i>=0)
       for i,row in zip(SITES,q['sites'][u],strict=True)for j,t in zip(SITES,row,strict=True)}
    assert w==transpose(w) or clean(w)==transpose(w)
    W.append(clean(w))
    Y.append(skew(((i,j)for i,j in combinations(AUX,2)if i//3<=4 or i%3 or j%3),q['flux'][u]))
    Z.append(skew(combinations(RAW,2),q['rawFlux'][u]))
    for mat in (Y[u],Z[u]):assert mat==transpose(mat,-1)
def sparse_rows(t):
    r=defaultdict(list)
    for (i,j),v in t.items():
        r[i].append((j,v))
    return r
Wrows=[sparse_rows(t)for t in W]
@cache(None)
def G(u,k,a,i):
    v=B*ext(i-3*k,a) if i>=0 and i%3==0 else 0
    return v+sum(z*ext(j-3*k,a)for j,z in Wrows[u].get(i,()))
@cache(None)
def PG(u,k,a,i):
    r=i//3
    return sum(p(i,j)*G(u,k,a,j)for j in range(3*(r-7),3*(r+8)))
def law(u,k,a):
    out=[]
    for t in range(-3,23):
        delta=G(u,k,a,3*t)-G(u,k,a,3*t-3)
        z1=A*G(u,k,a,3*t+1)+delta*bias[1]
        z2=A*G(u,k,a,3*t+2)+delta*bias[2]
        h=[2*A*delta+3*z1+z2,2*A*delta-3*z1+z2,2*A*delta-2*z2]
        assert min(h)>=0 and sum(h)==6*A*delta
        assert all(sum(mark(i,b)*v for i,v in enumerate(h))==6*z for b,z in [(1,z1),(2,z2)])
        out.extend(h)
    assert sum(out)==M and len(out)==78
    return tuple(out)
@cache(None)
def catalogue():return tuple(law(u,k,a)for k,u,a in laws)
def occupied(u):return [0]+[k for k in range(1,5)if not(MASK[u]>>(k-1)&1)]
def move(u,h):
    assert h not in [-x for x in occupied(u)] and h>-5
    delta=max(h,0)
    live={delta+x for x in occupied(u)}|{delta-h}
    bits=sum(1<<(i-1)for i in range(1,5)if i not in live)
    target=bits if bits in MASK else bits|8
    assert target in MASK and set(occupied(MASK.index(target)))<=live
    return delta,MASK.index(target)
@cache(None)
def movement(u,v,dh):
    arrivals=defaultdict(int)
    for i in occupied(u):
        arrivals[1-i]+=2
        arrivals[-1-i]+=2
    for i in occupied(v):
        arrivals[dh-i]+=4
    r=defaultdict(int)
    for h,c in arrivals.items():
        if h<=-5 or -h in occupied(u):continue
        d,t=move(u,h)
        for x in range(0,3*d,3):r[x,x]+=B*c
        accum(r,W[u],c)
        accum(r,W[t],-c,3*d,3*d)
    r=clean(r)
    assert r==transpose(r)
    return r
def jumps(weights):
    return {k*s:s*w for k,w in enumerate(weights,1)for s in (1,-1)if w}
def rimpp(u):
    # symmetrize KPU, keeping its half-plane term only across the origin
    h=defaultdict(int)
    for k,v in jumps(g['rim_pp']).items():
        for (i,j),w in W[u].items():
            t=j//3
            for n in range(t-7,t+8):
                h[i,3*(n+k)]+=w*p(j,3*n)*v
        for x in range(11):
            for y in range(-11,0):
                h[3*x,3*y]+=B*v*p(3*x,3*(y-k))
    accum(h,transpose(h))
    h=clean(h)
    assert h==transpose(h)
    assert all(-14<=i//3<=17 and -14<=j//3<=17 for i,j in h)
    return h
def comm(u):
    h=defaultdict(int)
    for k,v in jumps(q['shifts']).items():
        if k>0:
            for i in range(0,3*k,3):
                h[i-3*k,i]-=v*B
                h[i,i-3*k]-=v*B
        accum(h,W[u],-v,-3*k,0)
        accum(h,W[u],-v,0,-3*k)
    h=clean(h)
    assert h==transpose(h)
    return h
def auxrim(u):
    V=defaultdict(int)
    for (s,j,l),w in zip(g['RAW_SPECS'],g['rim_raw'],strict=True):
        assert abs(s)<=8 and j in [1,2] and l in [1,2]
        for t in range(-14,18):
            if -14<=t+s<=17:
                V[3*t+j,3*(t+s)+l]+=w
                V[3*(t+s)+l,3*t+j]-=w
    V=clean(V)
    assert V==transpose(V,-1)
    r=productmat(W[u],V)
    assert transpose(r)==scaled(productmat(V,W[u]),-1)
    return r
@cache(None)
def terms(u):
    rr=auxrim(u)
    total=defaultdict(int)
    accum(total,Y[u],4*B*D)
    accum(total,comm(u),D)
    accum(total,rimpp(u))
    return clean(total),scaled(Z[u],B*D**3),scaled(transpose(rr),D**2),scaled(rr,D**2)
@cache(None)
def side(u,v,d):
    h=defaultdict(int,terms(u)[0])
    accum(h,movement(u,v,d),S*D)
    return clean(h)

def audit():
    assert len(P)==15 and all(len(t)==3 and all(len(j)==3 for j in t)for t in P)
    assert all(m[0][0]>=0 for m in P)and P[0][0][0]>0 and sum(t[0][0]for t in P)==D
    for j,a,t in product(colors,colors,range(15)):
        assert P[t][j][a]==P[14-t][a][j]and abs(P[t][j][a])<=D
        if t in (0,14)and (j or a):assert P[t][j][a]==0
    assert all(ext(3*t,a)>=ext(3*t-3,a)for a in colors for t in range(-7,8))
    cat=catalogue()
    for u in masks:
        terms(u)
        for a in colors:
            assert law(u,15,a)==cat[825+a]
            for z in range(-9,69):assert G(u,-10,a,z)==G(u,-11,0,z)
    v=sum((k+1)*a for s in (q['shifts'],g['rim_pp'])for k,a in enumerate(s))
    assert v==vnew and Q(S,v)==Q(10**17,vnew)
    print('Checked P, 828 laws, all 27,225 site signs, 45 scalar monotonicities and price',Q(S,v))

# Ordinary and scalar laws.
def extra():
    return [(x,u,3)for u in masks for x in range(-5,2)if
       any(k in occupied(u) and k+1 not in occupied(u) and x-2< -k<=x+3 for k in range(3))]
extra_codes=extra()
assert len(extra_codes)==47
meta=laws+tuple(extra_codes)
@cache(None)
def scalar(x,u):
    parts=[2*A+3*mark(i,1)*bias[1]+mark(i,2)*bias[2]for i in colors]
    assert sum(parts)==6*A and min(parts)>=0
    masses=[sum(a*p for a,p in zip(k,parts,strict=True))for k in zip(*(law(u,x,i)for i in colors),strict=True)]
    assert all(t%(6*A)==0 for t in masses) and min(masses)>=0 and sum(masses)==6*A*M
    return tuple(t//(6*A)for t in masses)
@cache(None)
def book():return catalogue()+tuple(scalar(x,u)for x,u,_ in extra_codes)

# U5a signatures and disjoint pairs of masks.
N=875
@cache(None)
def bits(A):return tuple(k for k in range(3)if (A>>k)&1)
@cache(None)
def rows(u):
    return tuple(A for A in range(8) if all(
        i in occupied(u) and all(k not in occupied(u)or k in bits(A)for k in (i-1,i+1))
        for i in bits(A)))
@cache(None)
def cross(h,w,a,b):
    return all(k+h<4 and (k+h not in occupied(w) or k+h in bits(b))for k in bits(a))
@cache(None)
def sides(u,w,h,x):
    seen={0:0}
    for a in rows(u):
        for b in rows(w):
            if cross(h,w,a,b) and cross(-h,u,b,a) and all(-k>x+3 for k in bits(b)):
                seen[a]=b
    if seen[0]:return {0:seen[0]}
    return seen
def clamp(h):return max(-4,min(4,h))
def gate(x,c):return max(-6,min(-3,x if c==3 else x-5))
@cache(None)
def sig(u,w,h,x):
    z=sides(u,w,h,x)
    return 0 if z[0] else sum(1<<a for a in z)
@cache(None)
def tags(u):
    return sorted(set(sig(u,w,h,x)for w in masks for h in range(-4,5)for x in range(-6,-2)))
@cache(None)
def unlinked(d,u,v,l,r):
    for a,b in product(range(8),repeat=2):
        if (a or b) and (l>>a)&1 and (r>>b)&1 and cross(d,v,a,b) and cross(-d,u,b,a):
            return (a,b)
    return None
@cache(None)
def rect(d,u,v):
    choices=defaultdict(list)
    for l in tags(u):
        if not l:continue
        rr=tuple(r for r in tags(v)if r and not unlinked(d,u,v,l,r))
        if rr:choices[rr].append(l)
    return tuple((tuple(ll),rr)for rr,ll in choices.items())
@cache(None)
def signature_row(u,h):return tuple(sig(u,w,h,gate(x,c))for x,w,c in meta)


# The four sparse integer operators are contracted with the raw,
# convolved, site and site-then-convolved signals from the same tables.
# All sparse products, including the commutators, have already been
# evaluated over the integers. The contraction alone is bounded in fp64.

RANGE = range(-42, 81)
LABELS = tuple(product(range(-21, 52), colors))
assert len(RANGE) == 123 and len(LABELS) == 219
SHEET = float(2) ** -42
AVERAGE = float(2) ** -44


def fp(x):
    a = np.asarray(x, dtype=object)
    assert all(type(t) is int for t in a.flat)
    y = a.astype(np.float64)
    assert np.isfinite(y).all() and np.max(np.abs(y)) <= float(10**92)
    return y


def dense(pairs):
    a = np.zeros((123, 123))
    for (i, j), x in pairs.items():
        assert i in RANGE and j in RANGE
        assert type(x) is int and abs(x) < 10**92
        a[i+42, j+42] = float(x)
    return a


def raw_data():
    at = fp([[atom(t, c, i) for i in RANGE] for t, c in LABELS])
    pa = fp([[ext(i-3*t, c) for i in RANGE] for t, c in LABELS])
    apps = []
    for u in masks:
        values = []
        for f in G, PG:
            a = fp([[f(u, t, c, i) for i in range(-102, 141)] for t, c in LABELS])
            values.append((a, abs(a)))
        apps.append(values)
        PG.cache_clear()
        G.cache_clear()
    # Only the matrix acting on two convolved signals changes with v,d.
    stable = []
    for u in masks:
        _, z, left, right = map(dense, terms(u))
        stable.append(((at @ left, abs(at) @ abs(left)),
                       (at @ z + pa @ right, abs(at) @ abs(z) + abs(pa) @ abs(right))))
    return (pa, abs(pa)), apps, stable


def oriented(u, v, d, n, m, basis):
    pa, apps, stable = basis
    a = dense(side(u, v, d))
    side.cache_clear()
    movement.cache_clear()
    s = slice(60 - 3*d, 183 - 3*d)
    g0, pg = apps[v]
    left, raw = stable[u]

    def expand(i, op):
        cn = pa[i][:n] @ op + left[i][:n]
        return cn @ pg[i][:m, s].T + raw[i][:n] @ g0[i][:m, s].T

    return expand(0, a), expand(1, abs(a))


def enclosure(d, u, v, basis):
    n = 159 + 3*d
    f, g0 = oriented(u, v, d, n, 159, basis)
    r, g1 = oriented(v, u, -d, 159, n, basis)
    absolute = g0 + g1.T
    assert np.max(absolute) < float(10**148)
    lower = (f + r.T) - SHEET*absolute
    assert np.isfinite(lower).all()
    return lower


def subtraction(x):
    return x - AVERAGE*abs(x)


# A rectangular product of geometric classes is checked in one call.
# Rows that could contribute a negative entry get an individual lower
# projection. The rest are discharged together using a lower envelope.
def factors():
    groups = [2*A+3*mark(c, 1)*bias[1]+mark(c, 2)*bias[2] for c in colors]
    assert sum(groups) == 6*A and min(groups) >= 0
    full = np.asarray(book(), dtype=object)
    assert full.shape == (875, 78) and min(full.flat) >= 0
    assert (full.sum(axis=1) == M).all()
    blocks = full.reshape(N, 26, 3)
    small = []
    for i in range(26):
        if i in (5, 6):
            small.extend(blocks[:, i].T)
        else:
            w = blocks[:, i].sum(axis=1) // (6*A)
            assert (blocks[:, i] == w[:, None]*np.asarray(groups, dtype=object)).all()
            small.append(w)
    z = fp(np.stack(small, axis=1))
    assert z.shape == (N, 30)
    return fp(groups), z, fp(full)


def windows(mat, indices, coeff):
    # Flattening positions below 0 are all mapped to position 0.
    # At the opposite end, each out-of-range coefficient is zero.
    n, m = mat.shape
    assert 159 <= n <= 219 and n % 3 == 0
    assert 0 <= indices.min() and indices.max() < n // 3 + 25
    padded = np.zeros((n // 3 + 50, 3, m))
    padded[:25] = mat[0]
    padded[25:-25] = mat.reshape(-1, 3, m)
    scalar = sum(padded[:, k]*coeff[k] for k in colors)
    raw = np.lib.stride_tricks.sliding_window_view(scalar, 26, axis=0)
    result = np.empty((len(indices), 30, m))
    result[:, :5] = raw[indices, :, :5].transpose(0, 2, 1)
    result[:, 5:8] = padded[indices+5]
    result[:, 8:11] = padded[indices+6]
    result[:, 11:] = raw[indices, :, 7:].transpose(0, 2, 1)
    return result


@cache(None)
def permission_bits(u):
    data = np.asarray([signature_row(u, clamp(t)) for t in range(-43, 55)], dtype=np.uint16)
    assert data.shape == (98, N)
    assert set(np.unique(data)) <= set(tags(u))
    return data


@cache(None)
def membership(u, group):
    return np.isin(permission_bits(u), group)


def suspects(lower, allowed, tools):
    # Each possibly negative column dominates beta. If the lower
    # projection of beta is nonnegative, the entire row is safe.
    nontrivial = lower.min(axis=0) < 0
    if not nontrivial.any():
        return np.empty(0, dtype=np.int64)
    beta = lower[:, nontrivial].min(axis=1, keepdims=True)
    coeff, basis, _ = tools
    win = windows(beta, np.arange(len(allowed)), coeff)
    probe = win[:, :, 0] @ basis.T
    assert probe.shape == allowed.shape and np.isfinite(probe).all()
    return np.flatnonzero((probe < 0) & allowed)


def projected(lower, active, tools):
    coeff, basis, _ = tools
    heads, steps = np.divmod(active, N)
    unique, cuts = np.unique(heads, return_index=True)
    ends = np.append(cuts[1:], len(active))
    assert np.all(active[:-1] < active[1:])
    win = windows(lower, unique, coeff)
    answer = np.empty((len(active), lower.shape[1]))
    for k, (lo, hi) in enumerate(zip(cuts, ends, strict=True)):
        answer[lo:hi] = basis[steps[lo:hi]] @ win[k]
    return answer


def worst_bounds(columns, allowed, tools):
    # A slide without a negative entry cannot witness a negative dot product.
    count = len(columns)
    assert 1 <= count <= 32
    low = np.pad(columns.min(axis=0).reshape(-1, 3).min(axis=1), (25, 25))
    low[:25] = columns[:, 0].min()
    pick = np.flatnonzero(np.lib.stride_tricks.sliding_window_view(low, 26).min(axis=1) < 0)
    if not len(pick):
        return np.zeros(count), np.zeros(count, dtype=int)
    coeff, basis, _ = tools
    w = windows(columns.T, pick, coeff).transpose(0, 2, 1)
    costs = (w.reshape(-1, 30) @ basis.T).reshape(len(pick), count, N)
    assert np.isfinite(costs).all()
    np.copyto(costs, float(0), where=~allowed[pick, None, :])
    flat = costs.transpose(1, 0, 2).reshape(count, -1)
    best = flat.argmin(axis=1)
    return flat[np.arange(count), best], N*pick[best//N] + best%N


def prove_rectangle(z, left, right, tools, key):
    if z.min() >= 0:
        return 0, 0
    mat = subtraction(z)
    idx = suspects(mat, left, tools)
    other = suspects(mat.T, right, tools)
    transposed = len(other) < len(idx)
    if transposed:
        right, mat, idx = left, mat.T, other
    if not len(idx):
        return 0, 0
    block = projected(mat, idx, tools)
    assert np.isfinite(block).all()
    active = block.min(axis=1) < 0
    if not active.any():
        return len(idx), 0
    block = subtraction(block[active])
    labels = idx[active]
    stack = [np.arange(len(block))]
    covered = leaves = 0
    while stack:
        groups = stack[-32:]
        del stack[-32:]
        floor = np.stack([block[g].min(axis=0) for g in groups])
        lower, code = worst_bounds(floor, right, tools)
        for b, c, group in zip(lower, code, groups, strict=True):
            if b >= 0:
                covered += len(group)
                leaves += 1
                continue
            if len(group) == 1:
                x, y = int(labels[group[0]]), int(c)
                if transposed:
                    x, y = y, x
                raise ArithmeticError((key, divmod(x, N), divmod(y, N), float(b)))
            # This choice affects only the order in which we check a
            # disjoint partition, not the value of its lower bound.
            where = np.maximum(0, 3*int(c//N) - 75 + np.arange(78))
            mult = np.zeros(block.shape[1]+78)
            np.add.at(mult, where, tools[2][c%N])
            piece = block[group]
            width = np.ptp(piece, axis=0)*mult[:block.shape[1]]
            cut = piece[:, width.argmax()]
            first = cut > (cut.max()+cut.min())/2
            if first.all() or not first.any():
                first = np.arange(len(group)) < len(group)//2
            assert first.any() and (~first).any()
            stack.extend((group[first], group[~first]))
    assert covered == len(labels)
    return len(idx), leaves


def verify():
    np.seterr(all="raise")
    assert np.finfo(np.float64).nmant == 52 and np.finfo(np.float64).maxexp == 1024
    assert float.__getformat__('double').startswith("IEEE")
    assert len(plan) == 2486 and len(meta) == 875
    audit()
    tools = factors()
    basis = raw_data()
    tested = rectangles = pairs = cells = visits = groups = 0
    keys = plan
    for i, key in enumerate(keys, 1):
        d, u, v = key
        z = enclosure(d, u, v, basis)
        assert z.shape == (159+3*d, 159)
        cells += z.size
        for lt, rt in rect(min(d, 4), u, v):
            left = membership(u, lt)[:78+d]
            right = membership(v, rt)[:78]
            assert left.any() and right.any()
            a, b = prove_rectangle(z, left, right, tools, key)
            visits += a
            groups += b
            pairs += int(left.sum())*int(right.sum())
            rectangles += 1
        tested += 1
        if i % 250 == 0 or i == len(keys):
            print("triples", i, "products", rectangles, "projections", visits,
                  "leaves", groups, "permitted pairs", pairs, file=sys.stderr, flush=True)
    assert (tested, rectangles, cells, pairs) == (2486, 2601, 74969136, 4341662341564)
    assert vnew == 244709083731903178 and 4086485*vnew > 10**24
    return Q(B, vnew)


if __name__ == "__main__":
    value = verify()
    print(json.dumps({"interval": ["3/10", str(value)]}))
