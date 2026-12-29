"""MAR02401 downstream of TECR in l05_adrenoyl. At equal C24 input
compare peroxisomal DHA and 22:5 n-6 production as ABCD2 varies.
One desaturation spends NADH and O2. Net ester delivery costs one
ATP as in l08_abcd2. Each peroxisomal turn then releases one acetyl
group and shortens the chain by two, retaining the new cis bond at
position 4. Keep n-6 DPA distinct from the n-3 ELOVL2 substrate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_adrenoyl import product as four
from runs.contributions import l08_abcd2 as abc
from runs.contributions.l10_dha import tha
from runs.contributions.l10_eicosatriene import LinoleoylDesaturation, fads2, nadh, nad, oxygen
from runs.contributions.l10_elovl2 import product as five
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LongDesaturation(LinoleoylDesaturation):
    source = (
        "Sprecher 2000 mammalian pathway. Apply FADS2 delta-6 to "
        "9,12,15,18 and 9,12,15,18,21 chains. Borrow C18 dilute "
        "1/T unit input coefficients including implicit b5 reduction."
    )


class PolyeneImport(Component):
    source = (
        "doi:10.1248/bpb.b18-00723 mouse brain ABCD2 evidence for "
        "24:6 n-3. Extrapolate to human 24:5 n-6 as a conditional "
        "comparison. Assume equal 1 U midpoints and use dimer capacity "
        "left after C22 loading, negligible C22 displacement. Borrow "
        "0.279 U ATP midpoint and net intact CoA bookkeeping from "
        "l08_abcd2. Ester cleavage and reactivation unresolved."
    )
    dimer: Stock = reads_amount(U)
    saturated: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    omega3: Stock = reads_amount(U)
    omega6: Stock = reads_amount(U)
    local3: Stock = reads_amount(U)
    local6: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _free = dimer * (1 * U) / (1 * U + saturated + mono)
    _rate = turnover * _free * atp / (0.279 * U + atp) / (1 * U + omega3 + omega6)
    deliver3 = cycle(rate=_rate * omega3,
                     per_cycle=[move(1, omega3, local3), move(1, atp, adp), form(1, pi)], publish_extent=True)
    deliver6 = cycle(rate=_rate * omega6,
                     per_cycle=[move(1, omega6, local6), move(1, atp, adp), form(1, pi)], publish_extent=True)


outer6 = cell.stock(cytosol, "tetracosapentaenoyl_n6_coa", U)
outer3 = cell.stock(cytosol, "tetracosahexaenoyl_n3_coa", U)
# Shared with l10_dpa_perox, which initializes this pool.
inner6 = cell.stock(abc.peroxisome, "tetracosapentaenoyl_n6_coa", U)
parts: tuple[Component, ...] = (
    LongDesaturation(sites=fads2, substrate=four, product=outer6,
                     donor=nadh, spent=nad, oxidant=oxygen).named("delta6_c24_n6"),
    LongDesaturation(sites=fads2, substrate=five, product=outer3,
                     donor=nadh, spent=nad, oxidant=oxygen).named("delta6_c24_n3"),
    PolyeneImport(dimer=abc.active, saturated=abc.saturated, mono=abc.c22,
                  omega3=outer3, omega6=outer6, local3=tha, local6=inner6,
                  atp=abc.atp_c, adp=abc.adp_c, pi=abc.phosphate_c),
)
start: dict[Stock, Quantity] = {outer6: 0 * U, outer3: 0 * U}
