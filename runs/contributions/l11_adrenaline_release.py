"""Finite extracellular adrenaline from a chromaffin source.

Compare recipient Gi2 and Go turnover at fixed noradrenaline with
or without PNMT supply. Count one adrenaline throughout storage,
loading, priming, opening, release and either occupied receptor.
Use the common bath as a source-to-recipient boundary. No assumption
of a chromaffin cell coexpressing all recipient receptors.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_granule_ne import GranuleCommitment, NoradrenalineDischarge, dc, Access
from runs.contributions.l05_pnmt import stored
from runs.contributions import l11_adra2a as a, l11_adra2c as c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AdrenalineBinding(c.AlphaTwoC):
    source = (
        "R-HSA-400071 PMIDs 17900700 and 18162464. Assume equivalent "
        "agonist kinetics for adrenaline and noradrenaline, competing "
        "for one alpha2 site. Borrow alpha2C 1/(U T) association, "
        "0.5/T release and unit Gi2 exchange. Retain alpha2A Go arm."
    )


class AdrenalineExit(NoradrenalineDischarge):
    source = (
        "PMC2973888 mouse chromaffin secretion. Borrow noradrenaline "
        "one granule load per docking unit, CAPS priming and calcium "
        "dependence, 2/T discharge and equal effective bath volume."
    )


loaded, primed, opened, outside, on_a, on_c = states = tuple(
    cell.stock(cytosol, "adrenaline_" + stage, U) for stage in
    ("docked", "primed", "open", "outside", "adra2a", "adra2c")
)
parts: tuple[Component, ...] = (
    GranuleCommitment(cargo=stored, docked=dc.docked, loaded=loaded).named("adrenaline_commitment"),
    dc.DenseCoreRelease(docked=loaded, caps=dc.caps, occupied=primed, fused=opened, signal=dc.calcium,
                        ready=dc.ready, cis=dc.cis).named("adrenaline_priming"),
    Access(pool=primed).named("primed_adrenaline_access"),
    AdrenalineExit(opened=opened, fused=dc.fused, peptide=outside),
    Access(pool=outside).named("external_adrenaline_access"),
    *(AdrenalineBinding(peptide=outside, free=receptor, bound=occupied, ready=a.resting,
                        active=a.gi, gtp=a.gtp, gdp=a.gdp).named("adrenaline_" + name)
      for receptor, occupied, name in ((a.receptor, on_a, "alpha2a"), (c.receptor, on_c, "alpha2c"))),
    a.IsletGo(receptor=on_a, resting=a.trimer, active=a.active, partner=a.partner,
              gtp=a.gtp, gdp=a.gdp).named("adrenaline_go"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
