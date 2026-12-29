"""At matched VAMP4 arrivals vary additional STX6 and VTI1A.
Compare AP1 reuse and MPR fusion while both compete with GLUT4 for
STX16. The original l09_vps53 route draws on preassembled targets.
Here each pair holds STX6:VTI1A, target adds STX16 and cis adds
VAMP4. Count cis separately until NSF returns all four chains.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_stx16 import syntaxin
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_vps53 import held, membrane, snare, nsf
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SyntaxinReturn(Component):
    source = (
        "O43752 PMID 19620288 mammalian GARP interaction with STX6, "
        "STX16 and VAMP4. PMID 18195106 distinguishes the STX10 "
        "route. Assume ordered Q-SNARE recruitment, 1:1:1:1 sets "
        "and release of GARP on fusion. Borrow STX16 association "
        "and residence, VPS53 pairing and effective NSF ATP budget. "
        "Water and alpha-SNAP buffered. Use stable target chains "
        "as for GLUT4 return. PMID 35579278 hepatocyte STX6 52000 "
        "copies/cell does not resolve additional Golgi target U."
    )
    six: Stock = reads_amount(U)
    vti: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    sixteen: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    garp: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
    vamp: Stock = reads_amount(U)
    nsf: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    pairing = parameter(1 / (U * T), nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=binding * six * vti, per_cycle=[move(1, six, pair), spend(1, vti)])
    detach = cycle(rate=release * pair, per_cycle=[move(1, pair, six), form(1, vti)])
    complete = cycle(rate=binding * pair * sixteen,
                     per_cycle=[move(1, pair, target), spend(1, sixteen)])
    leave = cycle(rate=release * target, per_cycle=[move(1, target, pair), form(1, sixteen)])
    fuse = cycle(rate=pairing * target * carrier,
                 per_cycle=[move(1, target, cis), spend(1, carrier), form(1, garp)])
    reset = cycle(rate=activity * cis * nsf * atp,
                  per_cycle=[move(1, cis, vamp), form(1, six), form(1, vti), form(1, sixteen),
                             move(1, atp, adp), form(1, pi)], publish_extent=True)


six, vti, pair, target, cis = (
    cell.stock(cytosol, name, U) for name in (
        "available_stx6", "available_vti1a", "stx6_vti1a",
        "stx6_vti1a_stx16", "cis_stx6_vti1a_stx16_vamp4",
    )
)
parts: tuple[Component, ...] = (
    SyntaxinReturn(six=six, vti=vti, pair=pair, sixteen=syntaxin, target=target, carrier=held,
                   garp=membrane, cis=cis, vamp=snare, nsf=nsf, atp=atp_c, adp=adp_c, pi=phosphate_c),
    Access(pool=pair).named("stx6_pair_access"),
    Access(pool=target).named("stx6_target_access"),
    Access(pool=held).named("garp_vamp4_target_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (six, vti, pair, target, cis)}
