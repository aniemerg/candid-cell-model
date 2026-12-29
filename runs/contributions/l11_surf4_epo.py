"""At fixed mature ER erythropoietin, compare PCSK9 export and
COPI availability across active ARF1 inputs. Count one SURF4 from
binding through return, one EPO from ER through secretion. One slot
of the respective coat is retained only while coated.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l11_copi as back, l11_copii as forward
from runs.contributions.l11_sar1b import site
from runs.contributions.l11_yipf6 import FgfSecretion
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EpoCapture(Component):
    source = (
        "O15260 PMID 32989016 HEK293T and endogenous Hep3B EPO "
        "secretion depend on SURF4. Select receptor-dependent "
        "fraction only with 1:1 capture and rapid Golgi unloading. "
        "Borrow LRPAP1 1 T encounter and release and ARF1-COPI "
        "return at 0.5/T with unit partners. Assume mature ligand "
        "and buffered glycan processing. Keep the pre-existing "
        "SURF4 cohort stable. Hepatocyte median 2.45e6 copies/cell "
        "(PMID 35579278 row 2224) and 287.849/256.097 h half-lives "
        "(PMID 29449567 row 4710) lack active fraction and U,T mapping."
    )
    receptor: Stock = reads_amount(U)
    er: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    golgi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    load = cycle(rate=binding * receptor * er,
                 per_cycle=[move(1, er, bound), spend(1, receptor)])
    unload = cycle(rate=release * arrived,
                   per_cycle=[move(1, arrived, golgi), form(1, free)], publish_extent=True)


er, bound, loaded, outbound, arrived, golgi, free, coated, inbound, outside = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "er_epo", "er_surf4_epo", "copii_surf4_epo", "outbound_surf4_epo", "golgi_surf4_epo",
        "golgi_epo", "golgi_surf4", "copi_surf4", "inbound_surf4", "outside_epo",
    )
)
parts: tuple[Component, ...] = (
    EpoCapture(receptor=site, er=er, bound=bound, arrived=arrived, free=free, golgi=golgi),
    forward.Budding(cargo=bound, capacity=forward.free, loaded=loaded, outbound=outbound,
                    arrived=arrived).named("surf4_epo_export"),
    back.CopiRetrieval(arf=back.active, donor=free, free=back.free, coated=coated, inbound=inbound,
                       destination=site, recognition=0.5 / (U * U * T)).named("surf4_return"),
    FgfSecretion(golgi=golgi, exterior=outside).named("epo_secretion"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
