"""PMID 11402072 describes nonpumping truncations. Do not use
these as ATPases. Resolve regulation of the existing full-length
skeletal pump instead. PMID 33452371 shows sarcolipin association
in both calcium-free and calcium-loaded states with slower loading
in recombinant SERCA1a. Select SLN-positive skeletal muscle.

Vary sarcolipin with fixed ATP and pump pulse and compare MYLK2
calmodulin occupancy and SR calcium. Both new states hold one SLN
and one pump each. Only the loaded state carries two calcium ions.
Assume SLN exchange while empty and persistence through turnover.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_serca1 import FastRecovery, free, calcium, stored, atp_c, adp_c, phosphate_c
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SarcolipinCapture(BAF45Binding):
    source = "Assume 1/(U T) association and 0.5/T release for a closed SR sarcolipin pulse."


class RegulatedRecovery(FastRecovery):
    source = (
        "Test half the unoccupied calcium capture coefficient and "
        "three quarters of effective ATP-dependent transfer as illustrative "
        "sensitivities. Retain l01_serca1 escape 0.25/T and tight 2 Ca/ATP "
        "to isolate slowed binding from possible uncoupling. Protons buffered."
    )


sln, vacant, filled = states = tuple(cell.stock(cytosol, name, U) for name in (
    "sr_sarcolipin", "sr_serca1_sln", "sr_serca1_sln_two_calcium",
))
parts: tuple[Component, ...] = (
    SarcolipinCapture(scaffold=free, partner=sln, assembled=vacant),
    RegulatedRecovery(free=vacant, loaded=filled, ca=calcium, lumen=stored,
                      atp=atp_c, adp=adp_c, pi=phosphate_c,
                      capture=0.5 / (U * U * T), turnover=0.3 / (U * T)),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
