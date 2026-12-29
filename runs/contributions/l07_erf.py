"""ERK-dependent departure of ETS repressor factor through shared XPO1.

OPM-P01133-P50548. PMID 17081983 identifies EGF as the stimulus in
HeLa phosphoproteomics. PMC104371 supports direct ERK phosphorylation.
Use active nuclear ERK2. PMC321421 follows ERF S246/S251 and T526
and supports CRM1-dependent export. Count these three monitored marks
without resolving order. Treat triply marked ERF as a proxy for the
export-competent population, leaving additional marks and adaptor
identity unresolved. No direct CRM1 binding or target gene inferred.

At fixed active ERK2 compare time to export MITF with and without ERF
input. Each ERF carries its phosphates to cytosol. Count one XPO1
and Ran-GTP in each transit complex through stripping. Return both
to the existing hydrolysis route. Stop before ERF reentry and reset.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_mitf_exit import MitfExit, erk, mark, pore
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class ErfTransfer(mark.MitfKinase):
    source = "Assume MITF scale 1/(U² T) for each ERK2 transfer with rapid ATP exchange."


class ErfPassage(MitfExit):
    source = "Borrow MITF capture, abort 0.5/T, passage 1.5/T and RanBP2 stripping."


free, one, two, ready, bound = (
    cell.stock(nucleus, f"ets_erf_{key}", U)
    for key in ("unmarked", "1p", "2p", "3p", "3p_xpo1_ran")
)
arrived = cell.stock(cytosol, "ets_erf_3p_xpo1_ran", U)
outside = cell.stock(cytosol, "ets_erf_3p", U)
parts: tuple[Component, ...] = (
    *(ErfTransfer(enzyme=erk, before=x, after=y, atp=mark.atp_c,
                  adp=mark.adp_c).named(f"erf_erk2_{i}")
      for i, (x, y) in enumerate(((free, one), (one, two), (two, ready)))),
    ErfPassage(cargo=ready, bound=bound, receptor=pore.xpo1, ran=pore.ran_gtp,
               arrived=arrived, ranbp2=pore.ranbp2, stripped=pore.stripped, outside=outside),
    RemodelerAccess(pool=bound).named("erf_export_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, one, two, ready, bound, arrived, outside)}
