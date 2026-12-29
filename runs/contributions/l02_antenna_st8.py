"""R-HSA-1022133. PMID 10766765 reports activity on mono- and
disialylated LacNAc. Use Neu5Ac as the alpha2,8 acceptor, following
ST3GAL4 addition to Gal. Choose ST8SIA3 from the alternatives for
the pooled antennae. Stop at three Neu5Ac without inferring a chain
length distribution or requiring NCAM recognition.

Share the existing enzyme with the glycopeptide reporter, assuming
the latter is dilute. Equal illustrative 1 U acceptor half-points,
1/(U T) limiting rate per donor as in l11_st8sia3. Each event yields
one CMP. Count one, two and three Neu5Ac respectively, one site each.
More extension draws from the ST6GAL1 donor pool.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_st3gal4 import capped
from runs.contributions.l03_dystroglycan import golgi_stock, cmp
from runs.contributions.l06_st6galnac2 import donor
from runs.contributions.l11_st8sia3 import extend


class Oligosialylation(Component):
    source = __doc__
    enzyme: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    tri: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    _rate = activity * enzyme * sugar / (half + mono + di)
    second = cycle(rate=_rate * mono,
                   per_cycle=[move(1, mono, di), move(1, sugar, released)], publish_extent=True)
    third = cycle(rate=_rate * di,
                  per_cycle=[move(1, di, tri), move(1, sugar, released)], publish_extent=True)


di = golgi_stock("n_antenna_28_23_disialyl_lacnac")
tri = golgi_stock("n_antenna_28_28_23_trisialyl_lacnac")
route = Oligosialylation(enzyme=extend, sugar=donor, released=cmp, mono=capped, di=di, tri=tri)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {di: 0 * U, tri: 0 * U}
