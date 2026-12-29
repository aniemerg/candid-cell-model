"""Apical aPKC replenishes the binding-competent LLGL2 cohort.

PMC6561149 measured multiple sites on purified human LLGL2 treated
with PKC iota. PMID 24513855 showed a single conserved linker site
suffices for DLG GK binding. Track only that first effective phosphate,
without inferring membrane release or full multisite occupancy.
At fixed total LLGL2 vary apical PARD6G-PRKCI recruitment and compare
l12_scribble junction assembly. Count free, phospho, paired and
junctional once each. All except free carry the tracked phosphate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l11_pard6g import apical
from runs.contributions.l12_scribble import phospho_llgl2
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LinkerSwitch(Component):
    source = (
        "Q6P1M3. Assume one active kinase per apical partner set and rapid "
        "mixing of accessible LLGL2. Assume low occupancy, matching the "
        "1/T DLG association scale at unit inputs. Assume implicit "
        "phosphatase acts only on unpaired substrate over 4 T. Borrow "
        "2/T competition ceiling from the adjacent junction process."
    )
    active: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    erase = parameter(0.25 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(marked, capacity=ceiling * marked, grant=proportional)
    expose = cycle(rate=transfer * active * free * atp,
                   per_cycle=[move(1, free, marked), move(1, atp, adp)])
    reset = cycle(rate=erase * marked,
                  per_cycle=[move(1, marked, free), form(1, pi)])


free = cell.stock(cytosol, "unmodified_llgl2", U)
switch = LinkerSwitch(active=apical, free=free, marked=phospho_llgl2,
                      atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (switch,)
# Existing phospho cohort supplies the initial LLGL2.
start: dict[Stock, Quantity] = {free: 0 * U}
