"""R-HSA-3321805 and PMID 20018852. Reassign free KAT8 to NSL.

Human complex assays support broader H4 specificity. Select K5 and
K8 to distinguish this promoter-associated cohort from K16-focused
MSL. l07_h4 shares the finite donor with JADE and MSL, retaining NSL
and returning CoA with each transfer. K5 also competes with SMYD3.

Represent KANSL1/2/3 and other available NSL partners as one matched
set. Allocation releases the MSL3 from the original matched pair.
The existing KAT8-MSL3 supply and loss remain sole owners. Count KAT8
across original pairs and both complexes. Increasing NSL partners can
reduce MSL recruitment and K16 availability to SIRT1 at equal KAT8.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_h4 import assembled_nsl
from runs.contributions.l07_kmt2b import WradExchange
from runs.contributions.l07_msl import partners
from runs.nuclear_inventory import cell, nucleus


class Kat8Allocation(WradExchange):
    source = "Assume 1/(U T) encounter both ways during redistribution of available sets."


complement = cell.stock(nucleus, "nsl_complement_without_kat8", U)
msl3 = cell.stock(nucleus, "free_msl3", U)
parts: tuple[Component, ...] = (
    Kat8Allocation(original=partners, released=msl3, catalyst=complement, assembled=assembled_nsl),
)
start: dict[Stock, Quantity] = {complement: 0 * U, msl3: 0 * U}
