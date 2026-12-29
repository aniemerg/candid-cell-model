"""Reactome R-HSA-9759513 translation is owned by l06_cdh11.
UniProt P55287 supports the canonical signal-bearing type I membrane
protein. Use translation completion as the first tracked ER chain.
Resolve signal cleavage, then assume folding and glycan processing
permissive for general COPII entry. Retain the prodomain on Golgi
arrival. Count one chain across all forms, one signal per cleavage.
Borrow CDH1 cleavage kinetics (1/T and 1 U half response), CP access
and the common 0.9/(U T) COPII loading coefficient. No specific SEC24
paralog or endogenous mesenchymal expression level is inferred.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_cdh11 import precursor
from runs.contributions.l06_cdh1_spc import CadherinSignalRemoval, active
from runs.contributions.l06_cp_loop import FactorAccess
from runs.contributions import l11_copii as coat
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CDH11Processing(CadherinSignalRemoval):
    source = __doc__


signal = cell.stock(cytosol, "er_cdh11_signal", U)
er = cell.stock(cytosol, "er_procdh11", U)
loaded = cell.stock(cytosol, "copii_procdh11", U)
outbound = cell.stock(cytosol, "outbound_procdh11", U)
golgi = cell.stock(cytosol, "golgi_procdh11", U)
parts: tuple[Component, ...] = (
    FactorAccess(pool=precursor).named("cdh11_precursor_access"),
    CDH11Processing(enzyme=active, chain=precursor, product=er, signal=signal),
    coat.Budding(cargo=er, capacity=coat.free, loaded=loaded, outbound=outbound,
                 arrived=golgi).named("export_cdh11"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (signal, er, loaded, outbound, golgi)}
