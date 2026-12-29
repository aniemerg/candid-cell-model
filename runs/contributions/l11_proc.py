"""Follow a hepatic PROC pulse to a secreted, disulfide-linked zymogen.
Compare FURIN return to Golgi with and without surface substrate.
Two occupied enzyme states each hold one PROC and one FURIN.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_col23_surface import enzyme as surface
from runs.contributions.l06_cdh1_cleavage import furin
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free
from runs.contributions.l11_gas6 import GlaProcessing
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ProProteinC(GlaProcessing):
    source = (
        "R-HSA-159762. Assume carboxylated pro-PROC enters bulk COPII "
        "and loses its N-terminal propeptide via FURIN as for pro-GAS6. "
        "Select secreted single-chain intermediate, 2 T exit after "
        "1/(U T) binding and 1 T processing with buffered water."
    )


class SurfaceProteinC(GlaProcessing):
    source = (
        "PMID 28468828 mouse PROC in COS-1 cells and primary mouse "
        "hepatocytes. Select surface FURIN branch for internal cleavage "
        "in a conditional human pulse. Omit parallel intracellular "
        "and PC5/6 routes. Assume local retention until encounter, rapid "
        "dibasic trimming after cleavage and equal encounter and cut rates "
        "to the Golgi step. Count removed linker as a residue pair. "
        "Both chains remain associated. Stop before activation."
    )


er, loaded, outbound, pro, held, single, peptide, outside, captured, zymogen, linker = states = tuple(
    cell.stock(cytosol, "gla_proc_" + label, U) for label in (
        "er_pro", "copii", "outbound", "golgi_pro", "golgi_furin_bound", "single_chain",
        "propeptide", "outside_single", "surface_furin_bound", "outside_two_chain", "linker",
    )
)
parts: tuple[Component, ...] = (
    Budding(cargo=er, capacity=free, loaded=loaded, outbound=outbound, arrived=pro).named("proc_exit"),
    ProProteinC(pro=pro, enzyme=furin, held=held, mature=single, peptide=peptide),
    SurfaceDelivery(arrived=single, exposed=outside).named("proc_secretion"),
    SurfaceProteinC(pro=outside, enzyme=surface, held=captured, mature=zymogen, peptide=linker),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
