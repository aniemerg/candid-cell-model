"""R-HSA-9762333, PMID 28740178. Select membrane CDH11v
lacking the canonical cytosolic catenin-binding domain. Use the
common extracellular ANGPTL4 C-terminal fragment after secretion.
Assume the same signal processing and COPII selection as full-length
CDH11. Borrow Golgi FURIN processing from CDH1 as a replaceable
prodomain cleavage proxy. No specific convertase assignment inferred.

At matched ANGPTL4 supply compare release of CTNNB1 by canonical
CDH11 for different variant transcript inputs. Each occupied variant
retains a single ligand and no CTNNB1. Count one signal peptide
and one prodomain per delivered chain including all transit states.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_cdh11_release import cang
from runs.contributions.l05_cdh11v import precursor
from runs.contributions.l06_cdh1_spc import CadherinSignalRemoval, active
from runs.contributions.l06_cdh1_cleavage import furin
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free
from runs.contributions.l11_gas6 import GlaProcessing
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class VariantSignal(CadherinSignalRemoval):
    source = "Assume shared CDH11 signal cleavage with 1 U half-response and 1/T turnover."


class ProdomainRemoval(GlaProcessing):
    source = "Assume Golgi convertase capture on unit encounter scale, one cleavage/T, buffered water."


class VariantRetention(Component):
    source = "Assume canonical CDH11 ligand association and residence. Ignore shedding over the pulse."
    variant: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=on * ligand * variant, per_cycle=[move(1, variant, held), spend(1, ligand)],
                 publish_extent=True)
    detach = cycle(rate=off * held, per_cycle=[move(1, held, variant), form(1, ligand)])


signal, er, loaded, outbound, pro, captured, peptide, mature, surface, held = states = tuple(
    cell.stock(cytosol, "cdh11v_" + name, U) for name in (
        "signal", "pro_er", "copii", "outbound", "pro_golgi", "furin_bound", "prodomain",
        "golgi_mature", "surface", "cangptl4_bound",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=precursor).named("cdh11v_precursor_access"),
    Access(pool=cang).named("outside_cangptl4_access"),
    VariantSignal(enzyme=active, chain=precursor, product=er, signal=signal),
    Budding(cargo=er, capacity=free, loaded=loaded, outbound=outbound, arrived=pro).named("cdh11v_export"),
    ProdomainRemoval(pro=pro, enzyme=furin, held=captured, mature=mature, peptide=peptide),
    SurfaceDelivery(arrived=mature, exposed=surface).named("cdh11v_surface_delivery"),
    VariantRetention(variant=surface, ligand=cang, held=held),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
