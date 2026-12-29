"""One peroxisomal turn for a distinct imported C24:6 n-3 CoA pulse.

Human skin fibroblasts (doi:10.1074/jbc.M106326200) implicate ACOX1
and D-bifunctional protein. Human-GEM MAR02513, RHEA:39132 allow ACAA1
for thiolysis. At fixed THA-CoA compare loss of free ACAA1 with normal
import. Expect keto retention and less acetyl-CoA for peroxisomal CRAT.
Each turn uses two CoA moieties and returns both esterified (24 = 22 + 2).
Don't also seed this cohort in the generic acyl pool. DHA export omitted.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_hsd17b4 import PeroxisomalConversion, active, nad, nadh
from runs.contributions.l05_catalase import peroxisome, acox1, oxygen, peroxide, local
from runs.contributions.l06_acox1_cut import processed
from runs.contributions.l08_acot4 import acaa1, coa, acetyl
from runs.nuclear_inventory import cell


class Shortening(Component):
    source = (
        "MAR02513 ACAA1 alternative. Borrow dilute ACOX1 kinetics for both "
        "free forms and assume 1 T cleavage at unit enzyme and free CoA. "
        "Ignore competition for active sites in the tracer limit."
    )
    intact: Stock = reads_amount(U)
    cut: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    trans: Stock = reads_amount(U)
    oxidant: Stock = reads_amount(U)
    thiolase: Stock = reads_amount(U)
    oxo: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    cleavage = parameter(1 / (U * U * T), nonnegative=True)
    desaturate = cycle(
        rate=local.production * (intact + cut) * substrate * gas,
        per_cycle=[move(1, substrate, trans), move(1, gas, oxidant)], publish_extent=True,
    )
    split = cycle(
        rate=cleavage * thiolase * oxo * free,
        per_cycle=[move(1, oxo, product), move(1, free, fragment)], publish_extent=True,
    )


tha = cell.stock(peroxisome, "tha_coa", U)
enoyl = cell.stock(peroxisome, "trans2_dehydro_tha_coa", U)
hydroxy = cell.stock(peroxisome, "3r_hydroxy_tha_coa", U)
keto = cell.stock(peroxisome, "3_keto_tha_coa", U)
dha = cell.stock(peroxisome, "dha_coa", U)
parts: tuple[Component, ...] = (
    Shortening(intact=acox1, cut=processed, substrate=tha, gas=oxygen, trans=enoyl,
               oxidant=peroxide, thiolase=acaa1, oxo=keto, free=coa, product=dha, fragment=acetyl),
    PeroxisomalConversion(enzyme=active, enoyl=enoyl, hydroxy=hydroxy, keto=keto,
                          nad=nad, nadh=nadh).named("tha_middle"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (tha, enoyl, hydroxy, keto, dha)}
