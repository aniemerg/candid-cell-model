"""GP-P05166-0004658. PCC also carboxylates butyryl-CoA to ethylmalonyl-CoA.

PMID 6765947 (Kalousek 1980, enzyme purified from normal human liver,
abstract read) reports propionyl-CoA carboxylase with Km values of
0.08 mM ATP, 0.29 mM propionyl-CoA and 3.0 mM bicarbonate, and
carboxylation of butyryl-CoA "to a limited degree". The main reaction,
assembly, import and loss of PCC already exist in l10_propionyl,
l03_pccb, l03_pcc_import and l09_pcc_loss. This side reaction did not.

PMID 8725270 (Corydon 1996, human patients, abstract read) gives the
physiological consequence. Butyryl-CoA that SCAD (ACADS) does not
oxidize is alternatively metabolized by PCC to ethylmalonic acid.
PMID 22016388 names PCC and acetyl-CoA carboxylase as the two sources
of ethylmalonyl-CoA. The cytosolic source and its repair by ECHDC1
are in l06_echdc1. That enzyme is essentially cytosolic, so the matrix
ester is not repaired here.

Here matrix PCC takes butyryl-CoA from the ACADS step of l03_acads and
the ACOT9 and carnitine branches, with bicarbonate and ATP that
propionyl-CoA, pyruvate and CPS1 also use. The ester is hydrolyzed to
ethylmalonate and returns its CoA. Another component sees less crotonyl
entry to beta oxidation and less ETF reduction when ACADS is short, with
ethylmalonate rising. More active PCC raises both products together.

Butyryl carbon drained equals ester plus acid. Conversion of the ester
by methylmalonyl-CoA mutase and export of the acid are not modeled.
Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l03_acads import butyryl
from runs.contributions.l03_pdk4 import coa
from runs.contributions.l10_exchange import adp_m, atp_m
from runs.contributions.l10_propionyl import PropionylCarboxylation, bicarbonate, pcc
from runs.contributions.l10_respiration import phosphate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class ButyrylCarboxylation(PropionylCarboxylation):
    source = (
        "PMID 6765947 for the reaction by human liver PCC, relative rate "
        "not in the abstract. Assumed 5 percent of the l10_propionyl "
        "coefficient, same dilute rate law and stoichiometry of one "
        "bicarbonate and one ATP. The propionyl argument is butyryl-CoA. "
        "Mutual occupancy of the acyl site by the two esters is ignored "
        "as in the dilute parent law."
    )


class EthylmalonylRelease(Component):
    source = (
        "Assumed 0.1/T. The matrix thioesterase is not identified in the "
        "sources, so its amount is absorbed. Water is buffered."
    )
    ester: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    hydrolysis = parameter(0.1 / T, nonnegative=True)
    release = cycle(rate=hydrolysis * ester,
                    per_cycle=[move(1, ester, acid), form(1, free)], publish_extent=True)


ester = cell.stock(matrix, "matrix_ethylmalonyl_coa", U)
acid = cell.stock(matrix, "matrix_ethylmalonate", U)
parts: tuple[Component, ...] = (
    ButyrylCarboxylation(active=pcc, propionyl=butyryl, bicarbonate=bicarbonate, product=ester,
                         atp=atp_m, adp=adp_m, pi=phosphate,
                         activity=0.01 / (U * U * U * T)).named("l03b_pcc_butyryl_carboxylation"),
    EthylmalonylRelease(ester=ester, acid=acid, free=coa).named("l03b_ethylmalonyl_coa_hydrolysis"),
)
# Butyryl-CoA, bicarbonate and ATP keep the policies of l03_acot9,
# l05_ca5b and l10_propionyl. Illustrative: lower ACADS at fixed
# butyryl-CoA input and compare ethylmalonate with crotonyl-CoA.
start: dict[Stock, Quantity] = {ester: 0 * U, acid: 0 * U}
