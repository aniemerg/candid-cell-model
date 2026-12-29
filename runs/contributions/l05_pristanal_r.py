"""Human-GEM MAR03486 RHEA:25356. Follow a separate optional
3R ester through imported PHYH. Keep l06_phyh.ester for the
3S input used by l10_pristanal. HACL1 cleaves C20 to C19 aldehyde
and the same C1 thioester. Use peroxisomal ALDH3A2-2 on this
cohort, retaining the 2R acid before activation and AMACR entry.
Compare peroxisomal NAD availability to HSD17B4 and succinate
release at fixed PHYH import. CO2 comes from 2-oxoglutarate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions import l06_phyh as ph, l10_pristanate as local
from runs.contributions.l10_pristanal import hacl1, formyl
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell


class PristanalRRelease(Component):
    source = (
        "PMID 10468558. Assume dilute stereoisomers at shared TPP-loaded "
        "HACL1, borrowing 1/(U T) from the S route. Match existing PHYH "
        "and aldehyde oxidation midpoints for an isolated R pulse."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    one: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    split = cycle(rate=cleavage * enzyme * substrate,
                  per_cycle=[move(1, substrate, one), form(1, aldehyde)], publish_extent=True)


ester, hydroxy, internal, acid = states = tuple(
    cell.stock(ph.peroxisome, name, U) for name in (
        "phytanoyl_coa_3r", "2_hydroxyphytanoyl_coa_3r", "pristanal_2r", "pristanate_2r",
    )
)
parts: tuple[Component, ...] = (
    ph.PhytanoylHydroxylation(enzyme=ph.enzyme, ester=ester, keto=ph.keto, gas=ph.oxygen,
                              product=hydroxy, acid=ph.succinate, carbon=ph.carbon).named("phyh_3r"),
    PristanalRRelease(enzyme=hacl1, substrate=hydroxy, one=formyl, aldehyde=internal),
    local.LocalOxidation(enzyme=local.active, aldehyde=internal, acid=acid,
                         oxidized=local.nad, reduced=local.nadh).named("pristanal_2r_oxidation"),
    Access(pool=ph.keto).named("peroxisomal_phyh_keto_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
