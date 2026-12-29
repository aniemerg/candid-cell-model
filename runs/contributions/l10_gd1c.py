"""MAR08171. At matched GA1 input compare WSCD1 sulfate demand
and CMP return with ST8SIA5 present. Count one ganglioside per
acceptor, two sialate residues per GD1c and one CMP per transfer.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_wscd1 import gm1b
from runs.contributions.l02_b4galt3 import LipidTransfer
from runs.contributions.l06_gt1c import gt1c
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_st8sia3 import prime as st3gal4
from runs.contributions.l11_st8sia5 import extend, gd3, gt1b, donor, cmp, golgi_stock


class CSeriesPriming(LipidTransfer):
    source = (
        "UniProt Q11206 GT1c to GQ1c by similarity. Assume dilute "
        "c-series substrate for Golgi ST3GAL4 with the same 1/(U² T) "
        "coefficient as GA1 terminal galactose transfer in l02_wscd1. "
        "Compare GD1c formation at fixed GM1b with GT1c input. Each "
        "GP1c from GT1c adds two sialates, releasing two CMP."
    )


class TerminalDisialylation(Component):
    source = (
        "O15466 PMID 9199191 expressed human ST8SIA5. Add alpha2,8 "
        "Neu5Ac to terminal GM1b or GQ1c sialate (MAR08177, O15466 "
        "GP1c annotation). Assume GD3 and GT1b have "
        "priority. Use residual l11_st8sia5 capacity after both, "
        "same 1 U midpoints and 1/T at unit CMP-Neu5Ac. Assume "
        "buffered protons and access from the Golgi lumen."
    )
    enzyme: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    gq: Stock = reads_amount(U)
    gp: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    _available = enzyme * (1 * U) / (1 * U + first + second)
    _rate = activity * _available * donor / (1 * U + substrate + gq)
    cap_c = cycle(rate=_rate * gq,
                  per_cycle=[move(1, gq, gp), move(1, donor, released)], publish_extent=True)
    cap = cycle(rate=_rate * substrate,
                per_cycle=[move(1, substrate, product), move(1, donor, released)], publish_extent=True)


gd1c = golgi_stock("gd1c")
gq1c = golgi_stock("gq1c")
gp1c = golgi_stock("gp1c")
parts: tuple[Component, ...] = (
    CSeriesPriming(active=st3gal4, site=gt1c, donor=donor, product=gq1c,
                   released=cmp).named("st3gal4_gq1c"),
    TerminalDisialylation(enzyme=extend, first=gd3, second=gt1b, substrate=gm1b,
                          donor=donor, released=cmp, product=gd1c, gq=gq1c, gp=gp1c),
    Access(pool=gm1b).named("gm1b_sialate_access"),
)
start: dict[Stock, Quantity] = {gd1c: 0 * U, gq1c: 0 * U, gp1c: 0 * U}
