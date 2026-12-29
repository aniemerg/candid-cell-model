"""CPX-1172 ECO:0005547 and PMID 20498093 (inhibited reconstituted
core). Use a pentameric model as in doi:10.3389/fcell.2021.670882.
Count one each WASHC1, WASHC2A, WASHC3, WASHC4 and WASHC5 as an
assumption since the variant record leaves multiplicity unresolved.

Compare Arp2/3 recruitment and early endosomal tubule separation
across FAM21A availability. Retain one of each chain through
exposure. The WASH6P cohort is independently preassembled.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_wash import WashStimulation, filament, arp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class WashCore(Component):
    source = (
        "Assume a supplied SWIP-strumpellin pair and simultaneous "
        "encounter of the other three at 1/T at unit inputs. Assume "
        "stable subassemblies over the pulse, with final capture "
        "at 1/(U T). No obligatory assembly order inferred."
    )
    wash: Stock = reads_amount(U)
    fam: Stock = reads_amount(U)
    ccdc: Stock = reads_amount(U)
    trio: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    combine = parameter(1 / (U * U * T), nonnegative=True)
    finish = parameter(1 / (U * T), nonnegative=True)
    recruit = cycle(rate=combine * wash * fam * ccdc,
                    per_cycle=[move(1, wash, trio), spend(1, fam), spend(1, ccdc)])
    assemble = cycle(rate=finish * trio * pair,
                     per_cycle=[move(1, trio, closed), spend(1, pair)], publish_extent=True)


class WashExposure(WashStimulation):
    source = (
        "Borrow l12_wash exposure 0.8/T and promotion 1.2/(U² T) "
        "for a permissive retromer-positive endosomal pulse."
    )


wash, fam, ccdc, trio, pair, closed, exposed = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "available_washc1", "available_washc2a", "available_washc3",
        "washc1_fam21a_ccdc53", "swip_strumpellin", "cpx1172_closed", "cpx1172_exposed",
    )
)
parts: tuple[Component, ...] = (
    WashCore(wash=wash, fam=fam, ccdc=ccdc, trio=trio, pair=pair, closed=closed),
    WashExposure(inhibited=closed, exposed=exposed, sides=filament,
                 mobile=arp.free, engaged=arp.bound).named("washc1_fam21a_exposure"),
    # FAM21A is now spent by core assembly here and by the direct CPI-motif
    # capture of the CapZ heterodimer in l12_washc2a_capz (PMID 20498093),
    # so the owner of the stock carries its one allocation policy.
    Access(pool=fam).named("washc2a_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
