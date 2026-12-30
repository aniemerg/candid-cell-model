"""Additional mechanisms in the same physical HeLa state and derivative.

Choose protein allocation independently of chemistry. Cells never reconstruct
the running state from stock reports. Each subsystem reads live concentrations
and sends its derivative and transfers back to the same clock.
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace
import math

import numpy as np

from . import alkali, amino_transport, chromatin, copii, iron_control, pentose
from . import glutathione, hexosamine, nuclear_transport, proteasome, stress_translation
from . import mitochondrial_transport, purine_synthesis, ribosome_supply
from . import cofactor_clients, er_redox, lectin, mito_translation, one_carbon, recycling, surface
from . import calcium, early_response, endocytosis, mtor, quality_control
from . import microtubules, nicotinamide, peroxisomal_transport, ubiquitin_ligases
from . import protein_pairs, rna_capping, vacuolar
from . import cofactors, delivery, er_glycans, exosome, fuel, metals, metabolism as met, rna_machinery, salvage
from . import acetylation, asparagine, charging, clearance, folding, galactose, guanylate, induction, nuclear_rna
from . import matrix_iron, promotion, purine_entry, pyrimidines, respiratory, transferrin, translation_factors, uridine
from .energetics import MOLECULES_PER_FMOL


FAMILIES = (
    galactose, asparagine, induction, guanylate, transferrin, nuclear_rna,
    translation_factors, clearance, folding, purine_entry, uridine, respiratory, charging, acetylation,
    er_glycans, rna_machinery, metals, exosome, pyrimidines,
    alkali, amino_transport, copii, iron_control, pentose, chromatin,
    glutathione, hexosamine, stress_translation, nuclear_transport, proteasome,
    mitochondrial_transport, purine_synthesis, ribosome_supply,
    cofactor_clients, er_redox, lectin, mito_translation, one_carbon, recycling, surface,
    early_response, mtor, calcium, endocytosis, vacuolar,
    microtubules, nicotinamide, peroxisomal_transport, ubiquitin_ligases, cofactors, protein_pairs, rna_capping,
)


def combine(groups):
    by_gene, by_accession = {}, {}
    for group in groups:
        for gene, accession in group:
            if (by_gene.setdefault(gene, accession) != accession
                    or by_accession.setdefault(accession, gene) != gene):
                raise ValueError(f"Conflicting protein identity for {gene} {accession}")
    return tuple(by_gene.items())


@dataclass(frozen=True)
class Unified:
    scope: str = "all"
    chemistry: bool = True
    delivery_h: float = 6.0
    iron: transferrin.Transferrin = field(default_factory=lambda: transferrin.Transferrin(
        matrix_iron=matrix_iron.MatrixIron(),
    ))
    sugar: galactose.Galactose = field(default_factory=galactose.Galactose)
    purines: guanylate.Guanylate = field(default_factory=guanylate.Guanylate)
    entry: purine_entry.PurineEntry = field(default_factory=purine_entry.PurineEntry)
    synthesis: purine_synthesis.PurineSynthesis = field(default_factory=purine_synthesis.PurineSynthesis)
    folate: one_carbon.OneCarbon = field(default_factory=one_carbon.OneCarbon)
    rna_makeup: float = 1.
    uridylates: uridine.Uridine = field(default_factory=uridine.Uridine)
    pyrimidines: pyrimidines.Pyrimidines = field(default_factory=pyrimidines.Pyrimidines)
    respiration: respiratory.Respiratory = field(default_factory=respiratory.Respiratory)
    acetyl: acetylation.Parameters = field(default_factory=acetylation.Parameters)
    er: er_glycans.Parameters = field(default_factory=er_glycans.Parameters)
    er_oxidation: er_redox.Parameters = field(default_factory=er_redox.Parameters)
    lectins: lectin.Lectin = field(default_factory=lectin.Lectin)
    adhesion: surface.Parameters = field(default_factory=surface.Parameters)
    exonuclease: exosome.Exosome = field(default_factory=exosome.Exosome)
    coat: copii.Copii = field(default_factory=copii.Copii)
    histones: chromatin.Parameters = field(default_factory=chromatin.Parameters)
    thiols: glutathione.Glutathione = field(default_factory=glutathione.Glutathione)
    hexnac: hexosamine.Parameters = field(default_factory=hexosamine.Parameters)
    proteolysis: proteasome.Parameters = field(default_factory=proteasome.Parameters)
    orphan_bias: float = quality_control.ORPHAN_BIAS
    zinc_nM: float = 50.
    signal: induction.Induction = field(default_factory=induction.Induction)
    mtor: mtor.Parameters = field(default_factory=mtor.Parameters)
    folding: folding.Folding = field(default_factory=folding.Folding)

    def __post_init__(self):
        if self.scope not in ("redox", "pathways", "all"):
            raise ValueError("Choose redox, pathways or all")
        if not math.isfinite(self.delivery_h) or self.delivery_h <= 0.0:
            raise ValueError("Use a finite positive rate for delivery")
        if not math.isfinite(self.zinc_nM) or self.zinc_nM < 0:
            raise ValueError("Use a finite nonnegative zinc concentration")
        if not math.isfinite(self.rna_makeup) or self.rna_makeup < 0:
            raise ValueError("Use a finite nonnegative RNA precursor allowance")

    def extras(self):
        if self.scope == "redox":
            return ()
        groups = [m.GENES for m in FAMILIES]
        groups.extend((copii.CARGO_GENES, uridine.PPA, mito_translation.ENCODE_GENES, transferrin.REDUCTION))
        if self.scope == "all":
            groups.extend((promotion.extras(), acetylation.client_cohorts()))
        # Some live contributors (e.g. the MCT and PMCA partner BSG)
        # already belong to the shared metabolic cohort.
        base = dict(met.EXTENDED)
        return tuple((g, a) for g, a in combine((met.EXTENDED, *groups)) if g not in base)

    def template_tpm(self):
        if self.scope == "redox":
            return ()
        return {**guanylate.TEMPLATE_TPM, **exosome.TEMPLATE_TPM, **mito_translation.TEMPLATE_TPM}

    fallback_template = staticmethod(promotion.fallback_template)


def guanine_cost(program):
    # Commit exonic nucleotide equivalents at recruitment. Assume one G
    # per four RNA bases, using the same length-conditioned geometry
    # as nuclear transit for unresolved and aggregate messages.
    # Cap G is charged separately at pause release. Introns remain open.
    length = np.array([nuclear_rna.profile(g, program.length[i])[3]
                       for i, g in enumerate(program.names)])
    return length * 0.25 / MOLECULES_PER_FMOL


def routes(genes, consumers):
    """Use donor particle conventions with the HeLa replacement hazards."""
    chosen = {r.gene: r for r in delivery.REDOX}
    # Soluble PTS1 clients have one translocation wait. Their effective
    # pairing rates absorb peroxisomal volume. Catalase can clear shared
    # peroxide only once delivered and assembled.
    for gene, site in peroxisomal_transport.client_routes(genes).items():
        selected = peroxisomal_transport.POST_IMPORT_STEPS.get(gene, ())
        chosen[gene] = delivery.Route(gene, ("peroxisome_entry",), selected, site)
    # These human structures motivate the oligomer only. Intermediate
    # order and rates are borrowed from runs.oligomerization. 7RM9, human
    # MDH1 with malonate, doi:10.1021/acsomega.1c04385. Human cytosolic
    # GAPDH tetramers include inactive sites (S030441650300117X).
    # 8SK8 has six human liver GLUD1 chains.
    chosen.update({
        "MDH1": delivery.Route("MDH1", (), delivery.DIMER),
        "PPA1": delivery.Route("PPA1", (), delivery.DIMER),
        "GAPDH": delivery.Route("GAPDH", (), delivery.TETRAMER),
        "GLUD1": delivery.Route("GLUD1", ("matrix_entry",), ((1,1,2),(1,2,3),(3,3,6)), "matrix"),
        # Two surface transport sites per dimer in l08_znt1.
        "SLC30A1": delivery.Route("SLC30A1", ("er_entry",), delivery.DIMER, "membrane"),
    })
    # One existing TGT, surface transporter, TFRC or LDH owner each.
    # Their alternative oligomers remain in the donor scenario.
    reserved = {"QTRT1", "QTRT2", "SLC35F2", "SLC2A1", "LDHA", "LDHB", *dict(transferrin.GENES)}
    clients = folding.client_routes(genes)
    # Only the alternative a anchors charge coat capacity for the V0
    # cargo. Its other membrane members still need to enter the ER.
    for g, _ in (*vacuolar.CARGO_GENES, ("VMA21", "Q3ZAQ7")):
        clients[g] = "er"
    clients.update(er_redox.client_routes(genes))
    matrix = mitochondrial_transport.matrix_routes(genes)
    clients.update(matrix)
    homomers = promotion.assemblies()
    paths = promotion.deliveries()
    export = set(copii.client_genes(genes)) - reserved
    for g in genes:
        if g in reserved or g in chosen:
            continue
        h, path = homomers.get(g), paths.get(g)
        # All resolved delivery and assembly forms are eligible. Free
        # subunits and completed particles share one turnover owner, even
        # when the downstream reaction lacks a physical substrate map.
        nuclear = path is not None and "nuclear_entry" in path.stages
        if g not in clients and g not in export and not path and not h and g not in protein_pairs.NUCLEAR_ENTRY:
            continue
        if g in copii.OLIGOMERIC_EXIT:
            h = None
        waits = path.stages if path else ()
        factors = path.rates_per_t if path else ()
        if g in matrix and (not waits or waits[0] not in ("matrix_entry", "membrane_entry")):
            waits = ("matrix_entry" if matrix[g] == "matrix" else "membrane_entry",)
            factors = ()
        if nuclear and g in clients and waits[0] == "nuclear_entry":
            waits, factors = ("fold", *waits), (1., *factors)
        site = h.location if h else path.location if path else "cytosol"
        if g in matrix:
            site = matrix[g]
        if g in clients and not waits:
            kind = clients[g]
            waits = ({"folding": "fold", "matrix": "matrix_entry",
                      "inner_membrane": "membrane_entry", "er": "er_entry"}[kind],)
            site = kind if kind != "folding" else "cytosol"
        if site == "mitochondrial_matrix":
            site = "matrix"
        if g in protein_pairs.NUCLEAR_ENTRY and "nuclear_entry" not in waits:
            factors = (*(factors or (1.,) * len(waits)), 1.)
            site, waits = "nucleus", (*waits, "nuclear_entry")
        # Some donors specify the particle compartment without a
        # separate chain delivery. Use one shared entry for those forms.
        # The cytosolic GPX1 reaction borrows only the mitochondrial
        # donor's stoichiometry. Nuclear MAT2A sees shared soluble SAM.
        if g == "GPX1":
            site, waits, factors = "cytosol", (), ()
        elif h and not waits and site in ("matrix", "nucleus", "peroxisome"):
            waits = ({"matrix": "matrix_entry", "nucleus": "nuclear_entry",
                      "peroxisome": "peroxisome_entry"}[site],)
        if h:
            chosen[g] = delivery.Route(g, waits, h.steps, site, h.association_per_u_t,
                h.dissociation_per_t, h.occupancy_per_u, h.particles, h.product, factors)
        elif waits or path:
            chosen[g] = delivery.Route(g, waits, site=site, rate_factors=factors)
    # Separate entry and ER exit so a chain can wait for its partners
    # after the upstream folding/OST step. A stoichiometric coat client
    # is exported as a complex only once. Do not pair it a second time.
    for g in sorted(export):
        route = chosen.get(g, delivery.Route(g, site="membrane"))
        waits = route.waits or ("er_entry",)
        factors = route.rate_factors or (1.,) * len(waits)
        chosen[g] = replace(route, waits=(*waits, "er_exit"), rate_factors=(*factors, 1.))
    return tuple(chosen.values())


@dataclass
class Ready:
    activity: np.ndarray
    transcribe: np.ndarray
    initiate: np.ndarray
    decay: np.ndarray
    speed: float = 1.0
    partition: delivery.Partition | None = None
    active: dict | None = None
    totals: np.ndarray | None = None
    inputs: object = None
    relative: dict | None = None
    capacity: object = None
    request: np.ndarray | None = None
    export: tuple | None = None
    export_sites: dict | None = None
    occupancy: object = None
    storage: tuple | None = None
    respiration: object = None
    metals: object = None
    nuclear: object = None
    exosome: object = None
    regulation: object = None
    stress: object = None
    transport: object = None
    proteolysis: object = None
    intrinsic: np.ndarray | None = None
    particles: float | None = None
    mt_translation: object = None
    held: float = 0.
    termination: float = 1.
    early: object = None
    calcium: object = None
    pts1: object = None
    delivered: dict | None = None
    ligases: object = None
    pairing: object = None
    capping: object = None
    gradients: tuple | None = None


@dataclass
class Changes:
    changes: np.ndarray
    adenylates: np.ndarray
    supply: fuel.Supply
    readouts: dict
    pgm: float | None = None
    nadh: float = 0.
    glucose: float = 0.
    surface: np.ndarray | None = None
    triose: float = 0.


class Coupling:
    """Lay out the selected programs once and bind them by indices."""

    def __init__(self, cell):
        self.cfg = cfg = cell.config.unified
        self.program = b = cell.program
        self.base_count = len(met.GENES) + len(fuel.NEW)
        self.messages = cell.phase_indices[0]
        self.protein = cell.phase_indices[2]
        self.indices = cell.indices
        self.medium_ml = cell.well.medium_ml
        self.c = b.c
        self.fuel = cell.fuel
        self.first = self.stop = cell.size
        self.enabled = cfg.chemistry
        self.has_iron = self.has_signal = self.enabled and cfg.scope != "redox"
        self.routes = None
        self.focus = dict(combine(m.GENES for m in FAMILIES))
        self.focus.update(transferrin.REDUCTION)
        self.focus.update(copii.CARGO_GENES)
        self.focus.update(uridine.PPA)
        self.focus.update(mito_translation.ENCODE_GENES)
        self.focus["ATP5F1A"] = "P25705"
        self.focus["AK1"] = "P00568"
        self.read_genes = set((*met.GENES, *fuel.NEW, *self.focus))
        if self.enabled:
            table = delivery.REDOX if cfg.scope == "redox" else routes(b.genes, self.read_genes)
            self.routes = delivery.Delivery(b, table, cell.fuel.vol_m, rate_h=cfg.delivery_h)
            self.cargo = self.add(self.routes.size)
        if self.has_signal:
            self.configure_pathways(cell)
        self.span = slice(self.first, self.stop)

    def add(self, size):
        begin = self.stop
        self.stop += size
        return slice(begin, self.stop)

    def configure_pathways(self, cell):
        b, cfg, d = self.program, self.cfg, self.routes
        self.tgt = cell.transit_indices if cell.transit_slice is not None else None
        self.focus_idx = {g: cell.indices[g] for g in self.focus}
        self.focus_idx.update((g, cell.indices[g]) for g in respiratory.COMP_ACCESS if g in cell.indices)
        reference = cell.protein_u.copy()
        reference[d.indices] = d.reference
        self.reference_u = self.select(reference)
        self.pairs = protein_pairs.ProteinPairs(b, self.reference_u)
        self.paired = self.add(self.pairs.size)
        self.unpaired_u = self.pairs.reference
        self.rna_genes = dict((*nuclear_rna.MACHINERY, *rna_machinery.GENES))
        self.nucleus = nuclear_rna.NuclearRNA(
            b, machinery=True, reference_copies={g: self.unpaired_u[g] * self.c.copies_per_u
                                                for g in self.rna_genes},
        )
        self.rna = self.add(self.nucleus.size)
        self.signal = self.add(len(cfg.signal.stages))
        self.early = early_response.EarlyResponse(self.unpaired_u, self.c.copies_per_u)
        self.iron = self.add(len(cfg.iron.stages))
        # Retire the local constant UDP-glucose feed and finite XMP
        # buffer once their upstream reactions run in the same cell.
        self.sugar_model = replace(cfg.sugar, udp_glc_supply_u_h=0., udp_glcnac_supply_u_h=0.)
        self.guan_model = replace(cfg.purines, xmp_supply_fmol_h=0., initial_xmp_reserve_fmol=0.)
        self.entry_model = replace(cfg.entry, r5p_input_fmol_h=0.)
        self.sugar = self.add(len(cfg.sugar.stages))
        self.purines = self.add(len(cfg.purines.stages))
        self.entry = self.add(len(cfg.entry.stages))
        self.de_novo = self.add(cfg.synthesis.size)
        self.folate = self.add(cfg.folate.size)
        self.uridine = self.add(len(cfg.uridylates.stages))
        self.pyrimidine = self.add(len(cfg.pyrimidines.stages))
        self.cost = self.add(1)
        self.respiration = cfg.respiration.program(self.reference_u)
        self.mitoribosome = mito_translation.MitoTranslation(self.reference_u)
        self.tf_idx = {g: self.indices[g] for g, _ in transferrin.GENES}
        self.ire = {g: self.indices[g] for g in iron_control.TARGETS}
        self.ire_rna = {g: b.templates[i] / self.c.copies_per_u for g, i in self.ire.items()}
        self.regulator = iron_control.IronControl(self.reference_u, self.ire_rna)
        tails = np.r_[d.heads[1:], d.wait_count] - 1
        exiting = np.array([d.routes[i].waits[-1] == "er_exit" for i in d.clients])
        self.exit_rows = tails[exiting]
        names = tuple(d.genes[i] for i in d.clients[exiting]) + ("TFRC", "SLC35F2", "SLC2A1")
        self.coat = cfg.coat.program(
            names, self.reference_u, copies_per_u=self.c.copies_per_u,
            reference_gtp_mM=cfg.purines.initial_gtp_mM, reference_gdp_mM=cfg.purines.initial_gdp_mM,
        )
        self.contacts = surface.Surface(b, self.coat.routes, cfg.adhesion)
        self.adhesion = self.add(self.contacts.size)
        importing = np.array([d.routes[i].waits[-1] == "nuclear_entry" for i in d.clients])
        self.import_rows = tails[importing]
        self.terminal_rows = np.r_[self.exit_rows, self.import_rows]
        self.imports = nuclear_transport.NuclearTransport(self.unpaired_u, self.c.copies_per_u).program(
            d.genes[i] for i in d.clients[importing]
        )
        # The earlier insertion hazard also sets the first-passage time.
        # Only first insertions require COPII. All returning transporters
        # still use the existing recycling path.
        self.pre_surface = self.add(2)
        self.insert_h = cell.delivery
        self.surface_index = cell.surface_index
        self.surface_loss = cell.k_surface
        self.g_fmol = guanine_cost(b)
        self.clearance = clearance.Clearance(b, g_fmol_per_rna=self.g_fmol, reference_u=self.reference_u)
        self.decapping = self.add(self.clearance.size)
        self.exosome = cfg.exonuclease.program(b.names, self.clearance.names, self.g_fmol,
                                               self.unpaired_u, copies_per_u=self.c.copies_per_u)
        self.digest = self.add(self.exosome.size)
        reference_request = d.rates[d.heads] * d.start[d.heads]
        self.er = er_glycans.ErGlycans(b, d.delayed_genes, cfg.er, reference_u=self.reference_u)
        self.glycans = self.add(self.er.size)
        vc = self.c.cytosol_pl
        self.lectins = cfg.lectins.program(d.delayed_genes, self.reference_u, reference_request, self.er.clients)
        self.pdi = er_redox.ERRedox(
            d.delayed_genes, vc, reference_active_u=self.reference_u,
            reference_request_u_h=reference_request, parameters=cfg.er_oxidation,
        )
        self.er_thiols = self.add(self.pdi.size)
        state = cell.energy.base.initial
        self.glul = cofactor_clients.CofactorClients(vc)
        self.ammonium = self.add(len(self.glul.stages))
        self.initial_nh4 = self.glul.initial()[0] * cell.well.initial_cells / 1000
        self.nitrogen_accounts = self.add(3)
        # The ATP owner uses the full non-matrix water volume. Keep
        # cytosolic substrates and protein U in the narrower HeLa volume.
        self.atp_pl = cell.energy.base.parameters.cell_pl - self.fuel.vol_m
        self.pts1_rows = np.array([j for j, gene in enumerate(d.delayed_genes)
                                  if gene in peroxisomal_transport.TARGETS], dtype=np.intp)
        self.pts1_heads = d.heads[self.pts1_rows]
        self.peroxisome = peroxisomal_transport.PeroxisomalImport(
            (d.delayed_genes[j] for j in self.pts1_rows), self.reference_u, reference_request[self.pts1_rows],
            cytosol_pl=vc, reference_atp_mM=state.cyt_atp / self.atp_pl,
        )
        self.tracks = microtubules.Microtubules(
            b, reference_u=self.unpaired_u, reference_atp_mM=state.cyt_atp / self.atp_pl,
            reference_adp_mM=state.cyt_adp / self.atp_pl, reference_amp_mM=state.cyt_amp / self.atp_pl,
            reference_gtp_mM=cfg.purines.initial_gtp_mM, reference_gdp_mM=cfg.purines.initial_gdp_mM,
        )
        self.tubulin = self.add(self.tracks.size)
        # Calibrate unmeasured cargo density with the earlier entry
        # hazard and a quarter of the fed receptor stock ligand-bound.
        self.endocytosis = endocytosis.Endocytosis(
            self.reference_u, vc, .25 * cfg.iron.entry_h * self.reference_u["TFRC"],
            reference_atp_mM=state.cyt_atp / self.atp_pl, reference_gtp_mM=cfg.purines.initial_gtp_mM,
        )
        self.folding = mitochondrial_transport.MitochondrialImport(
            d, b, cfg.folding, reference_active_u=self.unpaired_u,
            reference_matrix_atp_mM=state.matrix_atp / self.fuel.vol_m,
            reference_cyt_atp_mM=state.cyt_atp / self.atp_pl,
        )
        self.leader = self.add(len(self.folding.stages))
        service = {s.name: i for i, s in enumerate(self.folding.fold.services)}
        self.srp = self.folding.fold.needs[:, service["srp"]]
        self.ribosome = ribosome_supply.RibosomeSupply(
            b, self.reference_u, self.c.copies_per_u,
            reference_ntp_mM=(state.cyt_atp / self.atp_pl, cfg.pyrimidines.initial_ctp_mM,
                              cfg.purines.initial_gtp_mM, cfg.uridylates.initial_utp_mM),
        )
        self.ribosomes = self.add(len(self.ribosome.stages))
        self.recycle = recycling.RibosomeRecycling(
            self.reference_u, self.c.copies_per_u, b.budget_h.sum(), reference_growth_h=self.c.growth,
            ribosome_loss_h=b.intrinsic[b.r], reference_atp_mM=state.cyt_atp / self.atp_pl,
            reference_gtp_mM=cfg.purines.initial_gtp_mM,
        )
        self.recycling = self.add(len(self.recycle.stages))
        # Preserve the fed loading rate after recognizing that some
        # non-translating particles were still occupied by recycling.
        available = b.free - self.recycle.sequestered_copies(self.recycle.initial())
        if available <= 0.:
            raise ValueError("Reference recycling exhausts unengaged particles")
        self.initiation_scale = b.free / available
        self.rp_sets = (1 + self.ribosome.spare_fraction) * b.particles / self.c.copies_per_u
        self.rrna0 = self.ribosome.inventory(self.ribosome.initial())
        self.adenylate0 = state.cyt_atp + state.cyt_adp + state.cyt_amp
        self.adenine_exchange = self.add(1)
        # Effective replacement of the pre-existing transcript complement.
        # Use the measured message stocks independently of future induction.
        self.rna_a0 = self.g_fmol @ b.templates
        self.amp_replacement_h = (1 - cfg.purines.rna_salvage_fraction) * (self.g_fmol @ (b.templates * b.rna_loss))
        self.factors = translation_factors.Factors(
            self.reference_u, reference_atp_mM=state.cyt_atp / self.atp_pl,
            reference_adp_mM=state.cyt_adp / self.atp_pl, reference_amp_mM=state.cyt_amp / self.atp_pl,
        )
        self.ca = calcium.Calcium(
            self.reference_u, cytosol_pl=vc, matrix_pl=self.fuel.vol_m,
            reference_atp_mM=state.cyt_atp / self.atp_pl, reference_matrix_atp_mM=state.matrix_atp / self.fuel.vol_m,
            reference_growth_h=self.c.growth, reference_cam_fraction=self.factors.eef2k_cam_fraction,
        )
        self.calcium = self.add(self.ca.size)
        self.quality = quality_control.HomomerQualityControl(d, cohort_count=len(b.names),
                                                              orphan_bias=cfg.orphan_bias)
        self.ligases = ubiquitin_ligases.Ligases(
            self.reference_u, cytosol_pl=vc, reference_atp_mM=state.cyt_atp / self.atp_pl,
        )
        self.degradation = proteasome.Proteasome(
            b, reference_u=self.reference_u, reference_atp_mM=state.cyt_atp / self.atp_pl,
            parameters=cfg.proteolysis, delivery=d,
        )
        self.cofactors = cofactors.Cofactors(
            vc, self.atp_pl, reference_u=self.reference_u,
            reference_atp_mM=state.cyt_atp / self.atp_pl, reference_adp_mM=state.cyt_adp / self.atp_pl,
            reference_nucleotides_mM=dict(GTP=cfg.purines.initial_gtp_mM, GDP=cfg.purines.initial_gdp_mM,
                                          UTP=cfg.uridylates.initial_utp_mM, CTP=cfg.pyrimidines.initial_ctp_mM,
                                          CDP=cfg.pyrimidines.initial(vc)[pyrimidines.INDEX["cdp_fmol"]] / vc),
        )
        self.metals = self.add(len(self.cofactors.stages))
        self.transport = metals.Metals(vc, reference_u=self.reference_u, initial_zinc_nM=cfg.zinc_nM,
                                       reference_zinc_fmol=self.cofactors.ref_zn)
        self.bath = self.add(len(self.transport.stages))
        initial_folding = self.folding.flux(
            reference_request, active_u=self.unpaired_u, cyt_atp_mM=state.cyt_atp / self.atp_pl,
            matrix_atp_mM=state.matrix_atp / self.fuel.vol_m, cytosol_pl=vc,
        )
        self.amino = asparagine.Asparagine(
            b, vc, trna_u=cell.pools, reference_u=self.reference_u,
            # Pre-intervention GOT2 branch in the shared fed 250 pg
            # preparation. Fix this boundary independently of perturbations.
            aspartate_reference_fmol_h=11.3625 * self.c.size_scale,
            reference_atp_mM=state.cyt_atp / self.atp_pl, reference_glutamine_mM=fuel.GLN,
        )
        self.aa = self.add(len(self.amino.stages))
        self.charging = charging.Charging(
            b, vc, trna_u=cell.pools, reference_u=self.reference_u, fuel_pl=self.fuel.vol,
            reference_atp_mM=state.cyt_atp / self.atp_pl, reference_gln_mM=fuel.GLN,
            reference_glu_mM=fuel.GLU, shared_zinc=True,
        )
        self.charged = self.add(len(self.charging.stages))
        self.carriers = amino_transport.AminoTransport(
            vc, self.fuel.vol, reference_u=self.reference_u, ref_free_fmol=self.charging.ref_free,
            boundary_in=self.charging.boundary_in, boundary_out=self.charging.boundary_out,
            reference_bath_glutamine_mM=self.fuel.p.uptake_reference_mM,
        )
        # Earlier system-A transport was normalized to NET glutamine
        # entry. Replace the reference contribution (including exchange
        # outwards) of the additional carriers at the fixed fed point.
        self.system_a = 1 - self.carriers.reference_glutamine_fmol_h / (3600 * fuel.UPTAKE * self.c.size_scale)
        self.pump = alkali.Alkali(
            self.reference_u, cytosol_pl=vc, medium_ml=self.medium_ml, cells=cell.well.initial_cells,
            atp_mM=self.amino.ref_atp, growth_h=self.c.growth,
            system_a_fmol_h=self.system_a * 3600 * fuel.UPTAKE * self.c.size_scale,
            aa_ions_fmol_h=self.carriers.reference_alkali_fmol_h,
        )
        self.alkali = self.add(len(alkali.STAGES))
        self.vacuole = vacuolar.Vacuolar(self.reference_u, cytosol_pl=vc, reference_atp_mM=self.amino.ref_atp)
        self.nta = acetylation.Acetylation(b, cfg.acetyl)
        self.terminal_marks = np.array([self.nta.genes.index(g) for g in self.pairs.terminal])
        self.acetyl = self.add(self.nta.size)
        self.chromatin = chromatin.Chromatin(vc, cfg.histones, size_scale=self.c.size_scale)
        self.histones = self.add(len(chromatin.STAGES))
        self.methionine = charging.FREE.index("M")
        self.cysteine = charging.FREE.index("C")
        self.glycine = charging.FREE.index("G")
        self.serine = charging.FREE.index("S")
        self.leucine = charging.FREE.index("L")
        self.arginine = charging.FREE.index("R")
        self.mtor = mtor.MTOR(
            b, reference_u=self.unpaired_u, reference_atp_mM=self.amino.ref_atp,
            reference_gtp_mM=cfg.purines.initial_gtp_mM, reference_gdp_mM=cfg.purines.initial_gdp_mM,
            reference_sam_mM=self.chromatin.initial()[chromatin.SAM] / vc,
            reference_leucine_mM=self.charging.ref_free[self.leucine] / vc,
            reference_arginine_mM=self.charging.ref_free[self.arginine] / vc,
            repressor_fraction=self.factors.cap_repressor_fraction, parameters=cfg.mtor,
        )
        self.nutrient_signal = self.add(self.mtor.size)
        self.thiols = self.add(len(cfg.thiols.stages))
        self.glu_to_gsh = self.add(1)
        self.hexnac = hexosamine.Hexosamine(vc, cfg.hexnac, hexose_pl=cell.met.cell_pl)
        self.hbp = self.add(self.hexnac.size)
        self.hbp_out = self.add(1)
        self.isr_index = np.array([self.indices[g] for g in ("EIF2AK4", "EIF2S1")])
        self.stress = stress_translation.StressTranslation(
            self.unpaired_u, vc, reference_growth_h=self.c.growth, reference_atp_mM=self.amino.ref_atp,
            gcn_loss_h=b.intrinsic[self.isr_index[0]], alpha_loss_h=b.intrinsic[self.isr_index[1]],
        )
        self.isr = self.add(len(self.stress.stages))
        self.ppp = pentose.Pentose(
            self.reference_u, vc, reference_growth_h=self.c.growth, nonoxidative=cell.met.path is not None,
            reference_nad_mM=cell.met.p.nad_uM / 1000, reference_atp_mM=self.amino.ref_atp,
        )
        self.pentose = self.add(len(pentose.STAGES))
        self.nadp0 = self.ppp.initial()[6:8].sum()
        self.nad = nicotinamide.Nicotinamide(
            vc, self.reference_u, cell.met.total_nad, reference_atp_mM=self.amino.ref_atp,
            reference_nad_mM=cell.met.p.nad_uM / 1000, reference_growth_h=self.c.growth,
            reference_prpp_mM=self.entry_model.start_mM[purine_entry.INDEX["prpp_fmol"]],
            reference_nadp_fmol=self.nadp0,
        )
        self.adpr0 = self.nad.initial()[2]
        self.nicotinamide = self.add(len(self.nad.stages))
        self.ppp_out = self.add(1)
        self.background(cell, initial_folding)

    def background(self, cell, initial_folding):
        # Open the matching parts of the old non-protein amide estimate
        # (5% of synthesized residues) and maintenance ATP demand. Reserve
        # one Gln + two high-energy phosphates per reference amidation
        # and two phosphates per G or U recharged. Use the nominal XMP supply
        # for reference GMPS rather than its initial substrate transient.
        b, base = self.program, cell.energy.base
        aa = self.amino
        asns = aa._asns(aa.ref_free[0], aa.ref_atp, aa.ref_gln, self.reference_u["ASNS"])
        # Use one effective UMP supply allowance for CTPS turnover,
        # an assumption independent of the available nucleoside level.
        ctps = self.cfg.uridylates.ump_supply_fmol_h
        hexnac = self.cfg.sugar.udp_glcnac_supply_u_h * self.c.cytosol_pl / 1000
        amide = asns + self.cfg.purines.xmp_supply_fmol_h + ctps + hexnac
        synthesis = b.length @ b.budget_h + b.mt_residues * (b.mt.intrinsic + self.c.growth)
        self.remaining_amide = max(0., 1 - amide / (0.05 * synthesis / MOLECULES_PER_FMOL))
        other = (1 - cell.met.background_adjustment) * base.other_cyt_demand_ref * 3600.
        # Assume one PRPS turnover (ATP to AMP) per reference XMP.
        cyt = (2 * amide - ctps + 2 * (self.cfg.purines.xmp_supply_fmol_h + self.cfg.pyrimidines.orotate_input_fmol_h)
               + 8 * (self.g_fmol @ b.messages.birth_h) + initial_folding.cyt_atp_to_adp_fmol_h
               + 2 * self.ribosome.reference_ntp_fmol_h.sum()
               + 2 * b.budget_h.sum() / MOLECULES_PER_FMOL)
        # Replace the non-elongating recharge and acetyl donor allowances
        # by their explicit rates. Never credit an intervention-dependent
        # change against a fresh estimate of the maintenance budget.
        for pool in (self.amino, self.charging):
            cyt += 2 * (pool.deacyl_h + self.c.growth) * pool.ref_charged.sum()
        self.first_marks = self.nta.initial(active_u=self.unpaired_u, growth_h=self.c.growth)
        marks = self.nta.flux(self.first_marks, complete_h=b.budget_h, active_u=self.unpaired_u,
                              atp_mM=aa.ref_atp, growth_h=self.c.growth)
        cyt += marks.atp_to_adp_fmol_h + 2 * marks.atp_to_amp_fmol_h
        cyt += self.mtor.reference_atp_to_adp_fmol_h + self.mtor.reference_gtp_to_gdp_fmol_h
        cyt += self.ca.reference_atp_to_adp_fmol_h
        cyt += self.pump.reference_atp_to_adp_fmol_h
        cyt += self.vacuole.reference_atp_to_adp_fmol_h
        cyt += self.nad.reference_atp_eq_fmol_h
        cyt += 2 * self.ligases.reference_atp_to_amp_fmol_h
        cyt += self.tracks.reference_gtp_to_gdp_fmol_h
        cyt += 2 * initial_folding.readouts.get("fold_srp_granted_u_h", 0.) * self.c.cytosol_pl / 1000
        cyt += self.peroxisome.reference_atp_to_adp_fmol_h + 2 * self.peroxisome.reference_atp_to_amp_fmol_h
        cyt += self.degradation.reference_atp_to_adp_fmol_h + 2 * self.degradation.reference_atp_to_amp_fmol_h
        # GCL and GSS each consume one ATP per maintained GSH.
        cyt += (2 * self.cfg.thiols.initial_gsh_mM * self.c.cytosol_pl
                * (self.c.growth + self.cfg.thiols.gsh_other_loss_h))
        self.replaced_atp = min(1., cyt / other)
        self.replaced_matrix = min(1., initial_folding.matrix_atp_to_adp_fmol_h / (3600. * base.matrix_demand_ref))

    def select(self, values):
        return {g: values[i] for g, i in self.focus_idx.items()}

    def tf_values(self, values):
        return {g: values[i] for g, i in self.tf_idx.items()}

    def initialize(self, cell, x, q):
        if self.cfg.sugar.initial_udp_gal_u is not None:
            q[salvage.INDEX["UDP_gal_uM"]] = self.cfg.sugar.initial_udp_gal_u
        if not self.enabled:
            return
        x[self.cargo] = self.routes.start
        if self.has_signal:
            baseline = cell.controls()
            g, drive, _, _ = cell.expression_request(
                0., x, baseline, cell.snapshot(x)[2], baseline.condition.glucose_mM
            )
            indices = self.nucleus.indices
            request = self.program.messages.birth_h[indices] * drive[indices]
            x[self.rna] = self.nucleus.initial(request, g)
            paused = x[self.rna][::7].sum()
            histone_start = self.chromatin.initial() / self.c.cytosol_pl
            self.capping = rna_capping.Capping(
                {g: self.unpaired_u[g] * self.c.copies_per_u for g, _ in rna_capping.GENES},
                reference_paused_copies=paused, reference_capped_copies=x[self.rna].sum() - paused,
                reference_gtp_mM=self.cfg.purines.initial_gtp_mM, reference_atp_mM=self.amino.ref_atp,
                reference_sam_mM=histone_start[chromatin.SAM], reference_sah_mM=histone_start[chromatin.SAH],
            )
            x[self.decapping] = self.clearance.initial()
            x[self.digest] = self.exosome.initial(
                g, self.program.templates * self.program.rna_loss,
                clearance_queued_copies=x[self.decapping].reshape(4, -1)[0],
                atp_mM=self.amino.ref_atp,
            )
            x[self.signal] = self.cfg.signal.initial()
            x[self.paired] = self.pairs.start
            x[self.nutrient_signal] = self.mtor.initial()
            loss = self.surface_loss + self.c.growth
            x[self.pre_surface] = cell.protein_u[self.surface_index] * loss / (self.insert_h + loss)
            sites = self.respiration.flux(self.reference_u, mt_relative=1.).iron_sites
            x[self.iron] = self.cfg.iron.initial(self.tf_values(cell.protein_u),
                                                medium_ml=self.medium_ml, matrix_sites=sites)
            x[self.sugar] = self.sugar_model.initial()
            delivered = self.competent(x, cell.protein_u)
            delivered[self.tf_idx["TFRC"]] -= x[self.iron][transferrin.INDEX["immature_u"]]
            x[self.glycans] = self.er.initial(active_u=self.reference_u, delivered_u=delivered)
            x[self.er_thiols] = self.pdi.initial()
            x[self.adhesion] = self.contacts.initial(delivered_chain_u=self.reference_u)
            x[self.purines] = self.guan_model.initial(self.c.cytosol_pl)
            # Assume 2 µM exchangeable PPi before the first turnover.
            x[self.purines][guanylate.INDEX["ppi_fmol"]] = .002 * self.c.cytosol_pl
            x[self.entry] = self.entry_model.initial(self.c.cytosol_pl)
            x[self.de_novo] = self.cfg.synthesis.initial(self.c.cytosol_pl)
            x[self.folate] = self.cfg.folate.initial(self.c.cytosol_pl)
            x[self.ammonium] = self.glul.initial()
            x[self.leader] = self.folding.initial()
            x[self.ribosomes] = self.ribosome.initial()
            x[self.recycling] = self.recycle.initial()
            x[self.uridine] = self.cfg.uridylates.initial(self.c.cytosol_pl, g6p_fmol=cell.met.g6)
            x[self.pyrimidine] = self.cfg.pyrimidines.initial(self.c.cytosol_pl)
            x[self.aa] = self.amino.initial()
            x[self.charged] = self.charging.initial()
            x[self.metals] = self.cofactors.initial()
            x[self.bath] = self.transport.initial(medium_ml=self.medium_ml)
            x[self.calcium] = self.ca.initial(medium_ml=self.medium_ml)
            x[self.alkali] = self.pump.start
            x[self.tubulin] = self.tracks.initial()
            x[self.acetyl] = self.first_marks
            x[self.histones] = self.chromatin.initial()
            self.adenyl_start = self.chromatin.adenyl_equivalents(x[self.histones])
            x[self.pentose] = self.ppp.initial()
            x[self.nicotinamide] = self.nad.initial()
            x[self.thiols] = self.cfg.thiols.initial(self.c.cytosol_pl)
            x[self.hbp] = self.hexnac.initial()
            x[self.isr] = self.stress.initial()

    def nad_adjust(self, x):
        return x[self.pentose][pentose.INDEX["nad_total_adjust_fmol"]]

    def carbon(self, x, q):
        """Additional fmol of three-carbon equivalents, including transferred Gal."""
        if not self.has_signal:
            return 0.
        hexose_u = q[salvage.INDEX["UDP_gal_uM"]] + sum(
            x[self.sugar][galactose.INDEX[k]] for k in (*galactose.HEX_DONORS, "gal_incorporated_u")
        )
        # ER trim releases the three glucose residues. The mannose and
        # GlcNAc use separate boundary supplies, outside this carbon ledger.
        hexose_u += er_glycans.GLUCOSE * x[self.glycans][er_glycans.INDEX["llo_u"]]
        sugars = 2 * (x[self.uridine][0] + self.c.cytosol_pl / 1000 * hexose_u)
        return sugars + np.dot(x[self.pentose][:6], (6., 6., 5., 5., 7., 4.)) / 3

    def feed(self, x, dose_nM, wash, zinc_nM=0.):
        self.cfg.iron.feed(x[self.iron], medium_ml=self.medium_ml, add_holo_nM=dose_nM, wash=wash)
        self.transport.feed(x[self.bath], medium_ml=self.medium_ml, add_zinc_nM=zinc_nM, wash=wash)
        if wash:
            self.pump.wash(x[self.alkali])
            x[self.calcium] = self.ca.feed(x[self.calcium], medium_ml=self.medium_ml, wash=True)

    def competent(self, x, totals):
        """Actual competent chain equivalents before catalytic interventions."""
        if self.routes is None:
            return totals
        amounts = totals.copy()
        d = self.routes
        amounts[d.indices] = d.partition(x[self.cargo], totals[d.indices]).competent
        return amounts

    def prepare(self, x, inputs, totals, transcribe, initiate, requested, mito, energy):
        ready = Ready(inputs.activity, transcribe, initiate, inputs.decay)
        if not self.enabled:
            return ready
        d = self.routes
        selected = totals[d.indices]
        ready.partition = d.partition(x[self.cargo], selected)
        ready.activity = d.activity(selected, ready.partition, inputs.activity)
        if not self.has_signal:
            return ready
        available = totals.copy()
        available[d.indices] = ready.partition.competent
        ready.totals, ready.inputs = totals, inputs
        rp_u = self.rp_sets * x[self.protein[self.program.r]]
        ready.particles = self.ribosome.capacity(x[self.ribosomes], rp_u) * self.c.copies_per_u
        ready.active = active = self.select(available * inputs.activity)
        ready.calcium = self.ca.available(x[self.calcium], active_u=active)
        ready.gradients = self.pump.gradients(x[self.alkali])
        ready.activity[self.indices["SLC25A12"]] *= ready.calcium.aralar_scale
        ready.activity[self.indices["BSG"]] *= 1 - self.ca.p.bsg_pmca_fraction
        ready.mt_translation = self.mitoribosome.availability(active)
        ready.held = self.recycle.sequestered_copies(x[self.recycling])
        ready.pts1 = self.peroxisome.flux(
            d.rates[self.pts1_heads] * x[self.cargo][self.pts1_heads],
            active_u=active, atp_mM=energy.cyt_atp / self.atp_pl,
        )
        ready.ligases = self.ligases.flux(active, atp_mM=energy.cyt_atp / self.atp_pl)
        loss_scale = self.quality.multiplier(ready.partition)
        loss_scale[self.pairs.indices] *= self.pairs.exposure(x[self.paired], available, self.cfg.orphan_bias)
        ready.proteolysis = self.degradation.flux(
            active_u=active, protein=x[self.protein], atp_mM=energy.cyt_atp / self.atp_pl,
            delivered_u=available, intrinsic_hazard_multiplier=loss_scale,
            other_tags_fmol_h=ready.pts1.atp_to_amp_fmol_h,
            ligases=ready.ligases.client_relative,
        )
        ready.intrinsic = self.program.intrinsic * ready.proteolysis.intrinsic_loss_scale
        ready.pairing = self.pairs.prepare(x[self.paired], available, inputs.activity, ready.intrinsic)
        active.update(zip(self.pairs.genes, ready.pairing.available_u, strict=True))
        ready.delivered = delivered = self.select(available)
        ready.respiration = self.respiration.flux(
            delivered, mt_relative=mito,
            activity=self.select(inputs.activity) if not np.all(inputs.activity == 1.) else None,
            matrix_iron=self.cfg.iron.matrix_contents(x[self.iron]), intrinsic_loss_h=self.select(ready.intrinsic),
        )
        # Catalytic inhibition alone leaves ligands bound. Partition from
        # the delivered, metal-eligible chain amount before intervention.
        vc = self.c.cytosol_pl
        ready.metals = self.cofactors.occupancy(
            x[self.metals], active_u=delivered, atp_mM=energy.cyt_atp / self.atp_pl,
            adp_mM=energy.cyt_adp / self.atp_pl,
            nucleotides_mM=dict(GTP=x[self.purines][3] / vc, GDP=x[self.purines][2] / vc,
                                UTP=x[self.uridine][1] / vc,
                                UDP=x[self.sugar][galactose.INDEX["cyt_udp_u"]] / 1000,
                                CTP=x[self.pyrimidine][4] / vc, CDP=x[self.pyrimidine][3] / vc),
        )
        ready.activity[self.indices["AK1"]] *= ready.metals.magnesium_relative["AK1"]
        for name in cofactors.MG_SITES:
            active[name] *= ready.metals.magnesium_fraction[name]
        # Reference rates of the phosphatases and NuRD already include
        # fed occupancy. Alter their available sites, never chain totals.
        for name in ("PPM1A", "PPM1B", "PPM1G"):
            active[name] *= ready.metals.magnesium_relative[name]
        for name in ("HDAC1", "HDAC2"):
            active[name] *= ready.metals.zinc_relative[name]
        ready.storage = self.cfg.uridylates.factors(
            x[self.sugar][galactose.INDEX["cyt_udp_glc_u"]], self.c.cytosol_pl
        )
        ready.relative = {g: active[g] / self.unpaired_u[g] for g, _ in induction.GENES}
        signal = self.cfg.signal.flux(
            x[self.signal], relative=ready.relative, stimulus=inputs.condition.egf_ng_ml / 10,
            growth_h=requested,
        )
        ready.capacity = self.factors.availability(
            active, atp_mM=energy.cyt_atp / self.atp_pl, adp_mM=energy.cyt_adp / self.atp_pl,
            amp_mM=energy.cyt_amp / self.atp_pl,
            repressor_u=self.mtor.repressor_u(x[self.nutrient_signal], active),
            cam_fraction=ready.calcium.cam_fraction,
        )
        ready.stress = self.stress.flux(
            x[self.isr], active_u=active, atp_mM=energy.cyt_atp / self.atp_pl,
            charged_fractions=stress_translation.charged_fractions(
                x[self.charged], self.charging, x[self.aa], self.amino),
        )
        # One bottleneck from all twenty charged tRNA families. Leave
        # the separate codon dwell response to queuine in Program.demand.
        ready.speed = ready.capacity.elongation * self.guan_model.elongation(x[self.purines], vc) * min(
            self.amino.availability(x[self.aa]), self.charging.availability(x[self.charged])
        )
        ready.initiate = initiate * (ready.capacity.loading * ready.stress.loading * self.initiation_scale)
        ready.initiate[self.indices["ATF4"]] *= ready.stress.atf4_selectivity
        for g, value in signal.loading.items():
            ready.initiate[self.indices[g]] *= value
        nucleotide = min(self.guan_model.availability(x[self.purines], vc),
                         min(1., max(0., energy.cyt_atp) / (max(0., energy.cyt_atp) + 0.08 * self.atp_pl)
                             * (1 + 0.08 / self.amino.ref_atp)),
                         self.cfg.uridylates.availability(x[self.uridine], vc),
                         self.cfg.pyrimidines.availability(x[self.pyrimidine], vc))
        ready.transcribe = transcribe * nucleotide
        for g, value in signal.transcription.items():
            ready.transcribe[self.indices[g]] *= value
        ready.early = self.early.flux(active_u=active)
        for gene, value in ready.early.transcription.items():
            ready.transcribe[self.indices[gene]] *= value
        for g, value in ready.stress.transcription.items():
            ready.transcribe[self.indices[g]] *= value
        # Replace direct delivery for these transcripts. Keep the request
        # separate to account for the nucleotides at nuclear recruitment.
        births = self.program.messages.birth_h
        ready.export_sites = {g: active[g] * self.c.copies_per_u for g in self.rna_genes}
        ready.nuclear = self.nucleus.occupancy(x[self.rna], ready.export_sites)
        paused = float(x[self.rna][::7].sum())
        ready.capping = self.capping.permission(
            {g: active[g] * self.c.copies_per_u for g, _ in rna_capping.GENES},
            paused_copies=paused, capped_copies=x[self.rna].sum() - paused,
            gtp_mM=x[self.purines][3] / vc, atp_mM=energy.cyt_atp / self.atp_pl,
            sam_mM=x[self.histones][chromatin.SAM] / vc, sah_mM=x[self.histones][chromatin.SAH] / vc,
        )
        ready.nuclear = replace(ready.nuclear, pause_drive=ready.nuclear.pause_drive * ready.capping.pause_scale)
        selected = self.nucleus.indices
        # QTRT transcripts use their own selected path. They sense
        # polymerase availability without a second set of transit waits.
        drive = ready.transcribe[selected]
        ready.transcribe *= ready.nuclear.transcription_drive
        ready.request = births * ready.transcribe
        ready.request[selected] = births[selected] * drive
        ready.export = self.nucleus.export(x[self.rna], ready.export_sites)
        rna_u_h = float(ready.export[1].sum() + ready.export[2].sum()) / self.c.copies_per_u
        waiting = x[self.cargo][self.import_rows]
        ready.transport = self.imports.flux(
            active, waiting, d.rates[self.import_rows] * waiting, gtp_mM=x[self.purines][3] / vc,
            gdp_mM=x[self.purines][2] / vc, rna_pore_request_u_h=rna_u_h,
        )
        if ready.transport.rna_pore_granted_u_h < rna_u_h:
            fraction = ready.transport.rna_pore_granted_u_h / rna_u_h
            capture, passage, parallel, pairs, occupied, free, channels = ready.export
            ready.export = (capture, passage * fraction, parallel * fraction, pairs,
                            occupied, free, channels * fraction)
        ready.transcribe[selected] = (ready.export[1] + ready.export[2]) / births[selected]
        ready.occupancy = self.clearance.occupancy(x[self.decapping], active)
        ready.exosome = self.exosome.activity(active, free_mg_mM=ready.metals.free_magnesium_mM)
        ready.decay = inputs.decay * self.clearance.decay(
            x[self.decapping], active, occupancy=ready.occupancy
        )
        ready.regulation = self.regulator.response(
            active_u=active, rna_u={g: self.ire_rna[g] * x[self.messages][i] for g, i in self.ire.items()},
            labile_u=x[self.iron][transferrin.INDEX["labile_iron_u"]],
        )
        for g, scale in ready.regulation.loading.items():
            ready.initiate[self.indices[g]] *= scale
        for g, scale in ready.regulation.decay.items():
            ready.decay[self.indices[g]] *= scale
        return ready

    def finish(self, x, ready, expr, energy, nutrients, supply, metabolism,
               q, dq, pmol_per_u, death_h, *, expose, glucose6p, cells, mito, transit=None):
        out = np.empty(self.stop - self.first)
        de = np.zeros(6)
        reads = {}
        if expose:
            reads.update(
                got2_budget_fmol_h=3600.0 * supply.got_budget,
                got2_spare_fmol_h=3600.0 * (
                    supply.got_budget - metabolism.shuttle - metabolism.amino_acid.aspartate
                ),
            )
        if not self.enabled:
            return Changes(out, de, supply, reads)
        d = self.routes
        complete = expr.complete_h[d.indices]
        g, vc = expr.growth, self.c.cytosol_pl
        c = self.c.copies_per_u
        active, inputs = ready.active, ready.inputs
        delivered = terminal = None
        if self.has_signal:
            atp, adp_mM = energy.cyt_atp / self.atp_pl, energy.cyt_adp / self.atp_pl
            gate = self.er.gate(x[self.glycans], active_u=active)
            offer = d.rates[d.heads] * x[self.cargo][d.heads] * gate.delivery_multiplier
            # One GTP each for SRP54 and SRα. Use the same effective
            # GTP permission as the cytosolic elongation factors.
            offer[self.srp] *= self.guan_model.elongation(x[self.purines], vc)
            lectin_grant = self.lectins.flux(offer, active_u=active, glycan_fraction=gate.delivery_fraction)
            available = lectin_grant.delivered_u_h
            redox_gate = self.pdi.gate(x[self.er_thiols], available, active_u=active)
            folded = self.folding.flux(
                available * redox_gate, active_u=active,
                cyt_atp_mM=atp, matrix_atp_mM=energy.matrix_atp / self.fuel.vol_m,
                cytosol_pl=vc, er_donor_fraction=gate.donor_fraction,
                leader_u=x[self.leader][0], growth_h=g,
            )
            delivered = folded.delivered_u_h
            tagging = ready.proteolysis.readouts["ubiquitin_tag_share"]
            pts1 = ready.pts1
            delivered[self.pts1_rows] = pts1.delivered_u_h * tagging
            immature = x[self.pre_surface]
            insertion = self.insert_h * np.maximum(0., immature)
            maturation = self.cfg.iron.maturation_h * max(0., x[self.iron][transferrin.INDEX["immature_u"]])
            request = np.empty(len(self.coat.names))
            request[:-3] = d.rates[self.exit_rows] * x[self.cargo][self.exit_rows]
            request[-3] = maturation * gate.tfrc_maturation_multiplier
            request[-2:] = insertion
            coat = self.coat.flux(request, active_u=active, gtp_mM=x[self.purines][3] / vc,
                                  gdp_mM=x[self.purines][2] / vc)
            adhesion = self.contacts.flux(
                x[self.adhesion], particle_arrivals_u_h=coat.particles_u_h, active_u=active, growth_h=g,
                intrinsic_loss_scale=ready.proteolysis.intrinsic_loss_scale,
            )
            terminal = self.terminal_rows, np.concatenate((
                coat.delivered_u_h[:-3], ready.transport.delivered_u_h,
            ))
        out[:d.size] = d.flux(x[self.cargo], ready.partition, complete, g, delivered, terminal,
                              intrinsic=ready.intrinsic)
        if expose:
            reads.update(d.readouts(x[self.cargo], ready.partition, complete,
                                    detailed=self.read_genes, delivered=delivered, terminal=terminal))
        if not self.has_signal:
            return Changes(out, de, supply, reads)

        def put(index, data):
            out[index.start - self.first:index.stop - self.first] = data

        first_pass = coat.delivered_u_h[-2:]
        put(self.paired, ready.pairing.changes(x[self.paired], g))
        put(self.leader, folded.dleader_u_h)
        # A newly completed chain is initially unphosphorylated. Both
        # phosphorylation fractions partition the total expressed cohort.
        isr_count = ready.totals[self.isr_index] * c
        replace_h = np.divide(expr.complete_h[self.isr_index], isr_count,
                              out=np.zeros(2), where=isr_count > 0.)
        ready.stress.dstate_h[:] -= x[self.isr] * replace_h
        put(self.pre_surface, expr.complete_h[self.surface_index] / c
            - (self.surface_loss + g) * immature - first_pass)
        signal = self.cfg.signal.flux(
            x[self.signal], relative=ready.relative, stimulus=inputs.condition.egf_ng_ml / 10, growth_h=g,
        )
        # One ZIP14 site for exchangeable medium Zn and reduced non-Tf Fe.
        iron = x[self.iron]
        background = (iron[len(transferrin.STAGES) + matrix_iron.INDEX["background_iron_pmol"]]
                      if self.cfg.iron.matrix_iron is not None else 0.)
        transport = self.transport.flux(
            x[self.bath], active_u=active, zinc_fmol=x[self.metals][1],
            free_zinc_nM=ready.metals.free_zinc_nM, iron_bath_pmol=background,
            cyt_labile_iron_u=iron[transferrin.INDEX["labile_iron_u"]] if self.cfg.iron.matrix_iron else 0.,
            growth_h=g, death_h=death_h, cells=cells, medium_ml=self.medium_ml,
        )
        tracks = self.tracks.flux(
            x[self.tubulin], totals_u=ready.delivered, active_u=active, atp_mM=atp, adp_mM=adp_mM,
            amp_mM=energy.cyt_amp / self.atp_pl, gtp_mM=x[self.purines][3] / vc,
            gdp_mM=x[self.purines][2] / vc, growth_h=g,
            intrinsic_loss_scale=ready.proteolysis.intrinsic_loss_scale,
        )
        entry_request = (self.cfg.iron.chemistry * inputs.activity[self.tf_idx["TFRC"]] * self.cfg.iron.entry_h
                         * max(0., iron[transferrin.INDEX["bound_u"]]))
        uptake = self.endocytosis.flux(
            active_u=active, requests_u_h=(entry_request,), atp_mM=atp, gtp_mM=x[self.purines][3] / vc,
        )
        vac = self.vacuole.flux(active, atp_mM=atp)
        tf = self.cfg.iron.flux(
            x[self.iron], totals_u=self.tf_values(ready.totals),
            completions_u_h=self.tf_values(expr.complete_h / c),
            intrinsic_loss_h=self.tf_values(ready.intrinsic), activity=self.tf_values(inputs.activity),
            growth_h=g, pmol_per_u=pmol_per_u, medium_ml=self.medium_ml, death_h=death_h,
            matrix_sites=ready.respiration.iron_sites,
            maturation_scale=coat.delivered_u_h[-3] / maturation if maturation > 0 else 0.,
            non_tf_u_h=transport.iron_u_h, rapid_scale=tracks.transferrin_rapid_scale,
            entry_scale=uptake.entry_scale[0],
            acidification=vac.acidification_relative, steap3_u=active["STEAP3"], dmt1_u=active["SLC11A2"],
            nadph_mM=self.ppp.nadph_mM(x[self.pentose]),
        )
        gal_index = salvage.INDEX["UDP_gal_uM"]
        gal = self.sugar_model.flux(
            x[self.sugar], active_u=active, udp_gal_u=q[gal_index],
            qtgal_u_h=dq[salvage.INDEX["spent_UDP_gal_uM"]], growth_h=g, cytosol_pl=vc,
        )
        dq[gal_index] += gal.udp_gal_change_u_h
        gln = max(0., nutrients[0]) / self.fuel.vol
        amino = self.amino.flux(
            x[self.aa], active_u=active, atp_mM=atp, glutamine_mM=gln,
            aspartate_fmol_h=3600. * metabolism.amino_acid.aspartate,
            expr=expr, growth_h=g,
        )
        charge = self.charging.flux(
            x[self.charged], active_u=active, atp_mM=atp, glutamine_fmol=nutrients[0],
            glutamate_fmol=nutrients[1], expr=expr, growth_h=g,
            zinc_fraction=ready.metals.zinc_fraction,
        )
        free = slice(0, self.charging.charged_start)
        carriers = self.carriers.flux(
            active_u=active, free_fmol=x[self.charged][free], glutamine_fmol=nutrients[0],
            glutamate_fmol=nutrients[1], bath_glutamine_mM=supply.bath, gradients=ready.gradients,
        )
        pump = self.pump.flux(
            x[self.alkali], active_u=active, system_a_fmol_h=supply.uptake * self.system_a * 3600.,
            aa_ions_fmol_h=carriers.alkali_fmol_h, atp_mM=atp, calcium_uM=ready.calcium.cyt_uM,
            cells=cells, growth_h=g, death_h=death_h,
        )
        charge.dstate_h[free] += carriers.charging_correction_fmol_h
        reduced = glutathione.INDEX["gsh_fmol"]
        oxidized = glutathione.INDEX["gssg_fmol"]
        pdi = self.pdi.flux(
            x[self.er_thiols], active_u=active, delivered_u_h=delivered, growth_h=g,
            cyt_gsh_fmol=x[self.thiols][reduced], cyt_gssg_fmol=x[self.thiols][oxidized],
            oxygen_mM=inputs.condition.oxygen_mM, pdi_intrinsic_h=ready.intrinsic[self.indices["P4HB"]],
        )
        gsh = self.cfg.thiols.flux(
            x[self.thiols], active_u=active, cysteine_fmol=x[self.charged][self.cysteine],
            glycine_fmol=x[self.charged][self.glycine], glutamate_fmol=nutrients[1],
            atp_mM=atp, nadph_mM=self.ppp.nadph_mM(x[self.pentose]), growth_h=g, cytosol_pl=vc,
            aqueous_add_fmol_h=pdi.cyt_peroxide_fmol_h,
        )
        gsh.dstate_h[reduced] += pdi.cyt_gsh_fmol_h
        gsh.dstate_h[oxidized] += pdi.cyt_gssg_fmol_h
        charge.dstate_h[self.cysteine] -= gsh.cysteine_use_fmol_h
        charge.dstate_h[self.glycine] -= gsh.glycine_use_fmol_h
        put(self.glu_to_gsh, gsh.glutamate_use_fmol_h * cells / 1000)
        metal = self.cofactors.flux(x[self.metals], active_u=active, atp_mM=atp, adp_mM=adp_mM,
                                    growth_h=g, occupancy=ready.metals)
        metal.dstate_h[1] = transport.zinc_derivative_fmol_h
        marks = self.nta.flux(x[self.acetyl], complete_h=expr.complete_h, active_u=active,
                              atp_mM=atp, growth_h=g, intrinsic=ready.intrinsic)
        hist = self.chromatin.flux(
            x[self.histones], active_u=active, methionine_fmol=x[self.charged][self.methionine],
            atp_mM=atp, acetyl_coa_fmol=x[self.acetyl][0], growth_h=g, oxygen_mM=inputs.condition.oxygen_mM,
            mtr_factor=self.cfg.folate.mtr_factor(x[self.folate], active_u=active, cytosol_pl=vc),
        )
        charge.dstate_h[self.methionine] += hist.methionine_fmol_h
        thf = purine_synthesis.INDEX["thf_fmol"]
        formyl = purine_synthesis.INDEX["formyl_thf_fmol"]
        folate = self.cfg.folate.flux(
            x[self.folate], active_u=active, thf_fmol=x[self.de_novo][thf], formyl_thf_fmol=x[self.de_novo][formyl],
            serine_fmol=x[self.charged][self.serine], glycine_fmol=x[self.charged][self.glycine],
            sam_fmol=x[self.histones][chromatin.SAM], atp_mM=atp, adp_mM=adp_mM,
            nadph_mM=self.ppp.nadph_mM(x[self.pentose]), nadp_mM=self.ppp.nadp_mM(x[self.pentose]),
            growth_h=g, cytosol_pl=vc, mtr_intrinsic_h=ready.intrinsic[self.indices["MTR"]],
            mtr_fmol_h=hist.readouts["chromatin_mtr_folate_methyl_used_fmol_h"],
        )
        charge.dstate_h[self.serine] -= folate.serine_use_fmol_h
        charge.dstate_h[self.glycine] -= folate.glycine_use_fmol_h
        hist.dstate_h[chromatin.SAM] -= folate.sam_to_sah_fmol_h
        hist.dstate_h[chromatin.SAH] += folate.sam_to_sah_fmol_h
        marks.dstate_h[0] += hist.acetyl_coa_fmol_h
        marks.dstate_h[1] += hist.coa_fmol_h
        selected = self.nucleus.indices
        rna = self.nucleus.flux(
            x[self.rna], request_h=ready.request[selected], growth_h=g,
            active_copies=ready.export_sites, export=ready.export, occupancy=ready.nuclear,
            decay_relative=ready.exosome.nuclear_relative,
        )
        production = ready.request
        production[selected] = rna.recruited_h
        if transit is not None:
            production[self.tgt] = transit.recruited_copies_h
        b = self.program
        degradation = b.messages.loss * ready.decay * b.templates * np.maximum(x[self.messages], 0.)
        caps = self.capping.costs(
            rna.readouts["nuclear_rna_pause_release_copies_h"], MOLECULES_PER_FMOL,
            capped_loss_copies_h=rna.readouts["nuclear_rna_capped_decay_copies_h"] + degradation[selected].sum(),
        )
        hist.dstate_h[chromatin.SAM] -= caps.sam_to_sah_fmol_h
        hist.dstate_h[chromatin.SAH] += caps.sam_to_sah_fmol_h
        clear = self.clearance.flux(
            x[self.decapping], degradation_h=degradation, active_u=active,
            growth_h=g, occupancy=ready.occupancy,
        )
        digested = self.exosome.flux(
            x[self.digest], active=ready.exosome, clearance_queued_copies=x[self.decapping].reshape(4, -1)[0],
            degradation_h=degradation, atp_mM=atp, growth_h=g,
        )
        clear.dstate_h.reshape(4, -1)[0] -= digested.clearance_capped_use_copies_h
        # Released bases enter salvage only once the body has been digested.
        decay_g = (self.g_fmol @ degradation + self.g_fmol[selected] @ rna.degraded_h
                   - clear.diverted_g_fmol_h + clear.gmp_fmol_h
                   - digested.diverted_g_fmol_h + digested.gmp_fmol_h)
        guanylate_mM = x[self.purines][:4] / vc
        nutrient_signal = self.mtor.flux(
            x[self.nutrient_signal], active_u=active, atp_mM=atp,
            pump_relative=vac.ragulator_relative,
            gtp_mM=guanylate_mM[3], gdp_mM=guanylate_mM[2],
            leucine_mM=x[self.charged][self.leucine] / vc, arginine_mM=x[self.charged][self.arginine] / vc,
            sam_mM=x[self.histones][chromatin.SAM] / vc, growth_h=g,
            intrinsic_loss_scale=ready.proteolysis.intrinsic_loss_scale,
        )
        entry = self.entry_model.flux(
            x[self.entry], active_u=active, atp_mM=atp, adp_mM=adp_mM,
            nad_mM=metabolism.nad / 1000, nadh_mM=metabolism.nadh / 1000,
            gtp_mM=guanylate_mM[3], xmp_mM=guanylate_mM[0], gmp_mM=guanylate_mM[1],
            growth_h=g, cytosol_pl=vc, g6p_mM=glucose6p / vc,
            released_guanine_fmol_h=dq[salvage.INDEX["released_guanine_pmol"]] * 1000 / cells,
            released_r5p_fmol_h=dq[salvage.INDEX["released_R5P_pmol"]] * 1000 / cells,
        )
        # Rapid PGI partition of the existing G6P/F6P amount. Use the
        # two Choe whole-cell values in metabolism.Parameters as a ratio,
        # then calculate enzyme-facing concentrations in cytosolic water.
        g6p = glucose6p * 0.0815 / (0.0815 + 0.0716)
        ribose = purine_entry.INDEX["ribose_5p_fmol"]
        ppp = self.ppp.flux(
            x[self.pentose], active_u=active, g6p_fmol=g6p, r5p_fmol=x[self.entry][ribose],
            growth_h=g, nad_mM=metabolism.nad / 1000, atp_mM=atp, gap_fmol=metabolism.gap_fmol,
            f6p_mM=(glucose6p - g6p) / vc,
            nadph_use_fmol_h=(gsh.nadph_to_nadp_fmol_h + folate.nadph_use_fmol_h
                              + tf.readouts["tf_steap3_nadph_u_h"] * vc / 1000.),
            nadph_supply_fmol_h=folate.nadph_supply_fmol_h,
        )
        entry.dstate_h[ribose] += ppp.r5p_fmol_h
        prpp = purine_entry.INDEX["prpp_fmol"]
        imp = purine_entry.INDEX["imp_fmol"]
        nad = self.nad.flux(
            x[self.nicotinamide], active_u=active, atp_mM=atp, nad_mM=metabolism.nad / 1000,
            prpp_mM=x[self.entry][prpp] / vc, ppi_mM=x[self.purines][guanylate.INDEX["ppi_fmol"]] / vc,
            growth_h=g,
        )
        ppp.dstate_h[pentose.INDEX["nad_total_adjust_fmol"]] += nad.nad_total_change_fmol_h
        entry.dstate_h[prpp] -= nad.prpp_use_fmol_h
        entry.dstate_h[ribose] += nad.r5p_fmol_h
        synthesis = self.cfg.synthesis.flux(
            x[self.de_novo], active_u=active, prpp_fmol=x[self.entry][prpp], imp_fmol=x[self.entry][imp],
            glutamine_fmol=nutrients[0] * vc / self.fuel.vol, aspartate_fmol=x[self.aa][0],
            glycine_fmol=x[self.charged][self.glycine], atp_mM=atp, adp_mM=adp_mM,
            amp_mM=energy.cyt_amp / self.atp_pl, gtp_mM=guanylate_mM[3], gmp_mM=guanylate_mM[1],
            gdp_mM=guanylate_mM[2], growth_h=g, cytosol_pl=vc, one_carbon_connected=True,
        )
        synthesis.dstate_h[thf] += folate.thf_change_fmol_h
        synthesis.dstate_h[formyl] += folate.formyl_thf_change_fmol_h
        entry.dstate_h[prpp] -= synthesis.prpp_use_fmol_h
        entry.dstate_h[imp] += synthesis.imp_change_fmol_h
        amino.dstate_h[0] -= synthesis.aspartate_use_fmol_h
        charge.dstate_h[self.glycine] -= synthesis.glycine_use_fmol_h
        # The glycolytic carbon balance ends at transfer to the nucleotide
        # ledger. A reverse transfer returns the five carbons to glycolysis.
        put(self.ppp_out, (ppp.co2_fmol_h + 5 * ppp.r5p_fmol_h) * cells / 3000)
        # Use the same nucleotide fractions for synthesis and decay.
        # The G and U charging arms share a single NME capacity.
        polymerize = self.g_fmol @ production
        cmp, cdp, ctp = x[self.pyrimidine][2:5] / vc
        ribo = self.ribosome.flux(
            x[self.ribosomes], rp_total_u=self.rp_sets * x[self.protein[b.r]],
            rp_completed_u_h=self.rp_sets * expr.complete_h[b.r] / b.chains[b.r],
            active_u=active, growth_h=g, ntp_mM=(atp, ctp, guanylate_mM[3], x[self.uridine][1] / vc),
            transport_capacity_u_h=ready.transport.unused_capacity_u_h,
        )
        glc, udp, ump = (galactose.INDEX[k] for k in ("cyt_udp_glc_u", "cyt_udp_u", "cyt_ump_u"))
        guan = self.guan_model.flux(
            x[self.purines], active_u=active, atp_mM=atp,
            adp_mM=adp_mM, glutamine_mM=gln, rna_g_fmol_h=polymerize,
            decay_g_fmol_h=decay_g, growth_h=g, cytosol_pl=vc,
            udp_mM=x[self.sugar][udp] / 1000, utp_mM=x[self.uridine][1] / vc, entry=entry,
            cdp_mM=cdp, ctp_mM=ctp,
        )
        ppi = guanylate.INDEX["ppi_fmol"]
        guan.dstate_h[ppi] += nad.ppi_fmol_h
        # The first RNA nucleotide retains its triphosphate. RNGTT
        # releases one Pi from it and generates PPi from the cap GTP.
        guan.dstate_h[ppi] += caps.ppi_fmol_h - rna.recruited_h.sum() / MOLECULES_PER_FMOL
        guan.dstate_h[guanylate.INDEX["gtp_fmol"]] -= caps.gtp_to_cap_fmol_h
        ppi_mM = x[self.purines][ppi] / vc
        uri = self.cfg.uridylates.flux(
            x[self.uridine], active_u=active, g6p_fmol=glucose6p, udp_glc_u=x[self.sugar][glc],
            udp_u=x[self.sugar][udp], ump_u=x[self.sugar][ump], atp_mM=atp, adp_mM=adp_mM,
            growth_h=g, cytosol_pl=vc, store_fmol_h=3600 * metabolism.store,
            release_fmol_h=3600 * metabolism.release, udp_charge_fmol_h=guan.udp_charge_fmol_h,
            rna_u_fmol_h=polymerize, decay_u_fmol_h=decay_g,
            cmp_mM=cmp, cdp_mM=cdp, ump_supply_fmol_h=0., ppi_mM=ppi_mM,
        )
        pyr = self.cfg.pyrimidines.flux(
            x[self.pyrimidine], active_u=active, atp_mM=atp, gtp_mM=guanylate_mM[3],
            glutamine_mM=gln, utp_mM=x[self.uridine][1] / vc,
            prpp_mM=x[self.entry][purine_entry.INDEX["prpp_fmol"]] / vc,
            cytosol_pl=vc, growth_h=g, cmp_charge_fmol_h=uri.cmp_charge_fmol_h,
            cdp_charge_fmol_h=guan.cdp_charge_fmol_h, cmp_hydrolysis_fmol_h=uri.cmp_hydrolysis_fmol_h,
            ump_hydrolysis_fmol_h=uri.ump_hydrolysis_fmol_h, rna_c_fmol_h=polymerize, decay_c_fmol_h=decay_g,
        )
        # Exchange with a single well pool. Track the nitrogen transferred
        # from cytidine separately for the glutamine sub-balance.
        bath_nh4 = (nutrients[fuel.J["ammonium_pmol"]] - inputs.history.ammonium) / (1e6 * self.medium_ml)
        glul = self.glul.flux(
            x[self.ammonium], active_u=active, mgatp_mM=ready.metals.mgatp_mM,
            glutamate_mM=nutrients[1] / self.fuel.vol, bath_ammonium_mM=bath_nh4, growth_h=g,
            ammonium_source_fmol_h=3600 * (supply.gls + metabolism.amino_acid.deamination) + pyr.ammonium_fmol_h,
        )
        put(self.nitrogen_accounts, np.array((glul.glutamine_fmol_h, pyr.ammonium_fmol_h,
                                              death_h * x[self.ammonium][0])) * cells / 1000.)
        # UMPS and HPRT1 consume the same PRPP.
        entry.dstate_h[purine_entry.INDEX["prpp_fmol"]] -= pyr.prpp_fmol_h
        guan.dstate_h[ppi] += pyr.ppi_fmol_h + hist.ppi_released_fmol_h
        uri.dstate_h[uridine.INDEX["utp_fmol"]] += pyr.utp_change_fmol_h
        gal.dstate_h[ump] += pyr.ump_change_fmol_h * 1000 / vc
        gal.dstate_h[glc] += uri.udp_glc_change_u_h
        gal.dstate_h[udp] += uri.udp_change_u_h
        gal.dstate_h[ump] += uri.ump_change_u_h
        # Only the RNA investment previously outside the nucleotide model
        # receives this effective NMP source. Replace expansion at the
        # initial RNA composition, not the observed transcription demand.
        # The four monophosphates still require actual ATP to recharge.
        # Previously opened G/C/U message costs retain their supply owners.
        makeup = self.cfg.rna_makeup * g * self.rrna0
        makeup[0] += self.cfg.rna_makeup * (g * self.rna_a0 + self.amp_replacement_h)
        # Assume feedback on unresolved NMP imports at their reference
        # products. Half the ceiling is available at the fed reference,
        # at most twice that rate on depletion. This avoids continuing
        # full replacement when rRNA production slows. Sense the total
        # adenylate pool, so rapid hydrolysis cannot create fresh AMP.
        relative_products = np.array((
            (energy.cyt_atp + energy.cyt_adp + energy.cyt_amp) / self.adenylate0,
            ctp / self.cfg.pyrimidines.initial_ctp_mM,
            guanylate_mM[3] / self.cfg.purines.rna_reference_gtp_mM,
            x[self.uridine][1] / (vc * self.cfg.uridylates.initial_utp_mM),
        ))
        makeup *= 2. / (1. + np.maximum(0., relative_products))
        recovered = ribo.nmp_fmol_h + makeup
        ntp = ribo.ntp_fmol_h
        guan.dstate_h[1] += recovered[2]
        guan.dstate_h[3] -= ntp[2]
        pyr.dstate_h[2] += recovered[1]
        pyr.dstate_h[4] -= ntp[1]
        uri.dstate_h[1] -= ntp[3]
        gal.dstate_h[ump] += recovered[3] * 1000 / vc
        # AMP is the fourth message nucleotide. Use the same base-count
        # approximation as G, preserving the separate salvaged fraction.
        atp_polymerized = ntp[0] + polymerize
        amp_return = recovered[0] + self.cfg.purines.rna_salvage_fraction * decay_g + synthesis.amp_formed_fmol_h
        rna_a = self.ribosome.inventory(x[self.ribosomes])[0] + x[self.purines][guanylate.INDEX["net_rna_g_fmol"]]
        # Count adenosyl groups sequestered in pyridine nucleotides,
        # including their ADP-ribose products awaiting hydrolysis.
        pyridine_a = self.nad.ref_nad + self.nad_adjust(x) + x[self.pentose][6:8].sum() + x[self.nicotinamide][2]
        pyridine_change = pyridine_a - self.nad.ref_nad - self.nadp0 - self.adpr0
        put(self.adenine_exchange, g * (rna_a + pyridine_a) + (1 - self.cfg.purines.rna_salvage_fraction) * decay_g
            - makeup[0] - synthesis.amp_formed_fmol_h)
        # G in mRNA has already released its PPi in Guanylate.flux.
        guan.dstate_h[ppi] += (
            ntp.sum() + 3 * polymerize + synthesis.ppi_formed_fmol_h
        )
        # GDP-Man, formerly maintained in salvage, is shared by glycan
        # assembly and QTMAN. Recycle each carrier nucleotide only once.
        man = salvage.INDEX["GDP_man_uM"]
        nac = galactose.INDEX["cyt_udp_glcnac_u"]
        er = self.er.flux(
            x[self.glycans], delivered_u_h=delivered, active_u=active,
            cyt_udp_glc_u=x[self.sugar][glc], cyt_udp_glcnac_u=x[self.sugar][nac],
            gdp_man_u=q[man], gtp_u=guanylate_mM[3] * 1000,
            qtman_u_h=dq[salvage.INDEX["spent_GDP_man_uM"]], growth_h=g,
            tfrc_delivery_u_h=tf.readouts["tf_tfrc_matured_u_h"],
            intrinsic=ready.intrinsic, probability=gate.probability,
        )
        dq[man] += er.gdp_man_u_h
        hbp = self.hexnac.flux(
            x[self.hbp], active_u=active, hexose_phosphate_fmol=glucose6p, glutamine_mM=gln,
            acetyl_coa_fmol=x[self.acetyl][0], utp_fmol=x[self.uridine][1],
            udp_glcnac_u=x[self.sugar][nac], atp_mM=atp, growth_h=g,
            recovered_glcnac_fmol_h=self.hexnac.recover_from_er(er.readouts["er_glycan_retired_u_h"]),
        )
        put(self.hbp_out, hbp.hexose_carbon_diverted_fmol_h * cells / 3000)
        marks.dstate_h[0] += hbp.acetyl_coa_fmol_h
        marks.dstate_h[1] += hbp.coa_fmol_h
        uri.dstate_h[uridine.INDEX["utp_fmol"]] += hbp.utp_fmol_h
        gal.dstate_h[nac] += hbp.udp_glcnac_u_h
        guan.dstate_h[ppi] += hbp.ppi_released_fmol_h + ready.proteolysis.ppi_released_fmol_h
        guan.dstate_h[ppi] += pts1.ppi_released_fmol_h * tagging
        guan.dstate_h[ppi] += ready.ligases.ppi_released_fmol_h
        gal.dstate_h[glc] += er.cyt_udp_glc_u_h
        gal.dstate_h[nac] += er.cyt_udp_glcnac_u_h
        gal.dstate_h[udp] += er.cyt_udp_u_h
        gal.dstate_h[ump] += er.cyt_ump_u_h
        guan.dstate_h[guanylate.INDEX["gtp_fmol"]] += er.gtp_u_h * vc / 1000
        guan.dstate_h[guanylate.INDEX["gdp_fmol"]] += er.gdp_u_h * vc / 1000
        guan.dstate_h[ppi] += er.ppi_u_h * vc / 1000
        cytosolic_residues_h = expr.complete_h @ b.length
        recycle = self.recycle.flux(
            x[self.recycling], complete_copies_h=expr.complete_h.sum(), active_u=active,
            atp_mM=atp, gtp_mM=guanylate_mM[3], growth_h=g,
        )
        # ATP-to-AMP adjustments are relative to one charge per residue.
        # Count the actual charging, ASNS and acetate activation once.
        guan.dstate_h[ppi] += (cytosolic_residues_h / MOLECULES_PER_FMOL
                               + charge.atp_to_amp_fmol_h + amino.atp_to_amp_fmol_h
                               + marks.ppi_released_fmol_h + uri.readouts["uridine_ppi_fmol_h"])
        hydrolyzed = uridine.hydrolysis(ppi_mM, active, vc)
        guan.dstate_h[ppi] -= hydrolyzed
        elongation_gtp = 2 * cytosolic_residues_h / MOLECULES_PER_FMOL
        srp_cost = 2 * folded.readouts.get("fold_srp_granted_u_h", 0.) * vc / 1000
        gtp_hydrolysis = (elongation_gtp + coat.gtp_to_gdp_fmol_h + ready.transport.gtp_to_gdp_fmol_h
                          + uptake.gtp_to_gdp_fmol_h + srp_cost
                          + nutrient_signal.gtp_to_gdp_fmol_h
                          + tracks.gtp_to_gdp_fmol_h
                          + synthesis.gtp_to_gdp_fmol_h + ribo.gtp_to_gdp_fmol_h + recycle.gtp_to_gdp_fmol_h)
        guan.dstate_h[guanylate.INDEX["gtp_fmol"]] -= gtp_hydrolysis + tracks.gtp_bound_net_fmol_h
        guan.dstate_h[guanylate.INDEX["gdp_fmol"]] += gtp_hydrolysis - tracks.gdp_bound_net_fmol_h
        ca = self.ca.flux(
            x[self.calcium], active_u=active, atp_mM=atp, matrix_atp_mM=energy.matrix_atp / self.fuel.vol_m,
            growth_h=g, death_h=death_h, cells=cells, medium_ml=self.medium_ml,
            availability=ready.calcium, ip3_uM=inputs.condition.ip3_uM,
        )
        for index, response in ((self.signal, signal), (self.iron, tf), (self.sugar, gal),
                                (self.alkali, pump),
                                (self.calcium, ca), (self.tubulin, tracks), (self.nicotinamide, nad),
                                (self.purines, guan), (self.aa, amino), (self.rna, rna),
                                (self.decapping, clear), (self.entry, entry), (self.uridine, uri),
                                (self.charged, charge), (self.acetyl, marks), (self.metals, metal),
                                (self.glycans, er), (self.digest, digested), (self.bath, transport),
                                (self.pyrimidine, pyr), (self.pentose, ppp), (self.histones, hist),
                                (self.hbp, hbp), (self.thiols, gsh), (self.isr, ready.stress),
                                (self.ribosomes, ribo), (self.de_novo, synthesis),
                                (self.folate, folate), (self.ammonium, glul),
                                (self.nutrient_signal, nutrient_signal),
                                (self.er_thiols, pdi), (self.adhesion, adhesion), (self.recycling, recycle)):
            put(index, response.dstate_h)
            if expose:
                reads.update(response.readouts)
        # Rates above are fmol per cell per hour. The fuel offer and carbon
        # module use seconds. Both amidations form one glutamate per Gln.
        opened = guan.glutamine_fmol_h + amino.glutamine_fmol_h + pyr.glutamine_fmol_h + hbp.glutamine_fmol_h
        opened += synthesis.glutamine_use_fmol_h
        residual = supply.amide * self.remaining_amide
        # Replace the cytosolic part of the former residue shares. Debit
        # charge minus deacylation and protein turnover from the actual
        # Gln/Glu stocks, leaving mitochondrial translation on its prior.
        mt = (expr.residues_s - cytosolic_residues_h / 3600.
              - max(0., mito) * self.fuel.mt_loss) / MOLECULES_PER_FMOL
        q_net = charge.gln_demand_fmol_h + charge.glutamine_correction_fmol_h - charge.gln_recycle_fmol_h
        e_net = charge.glu_demand_fmol_h + charge.glutamate_correction_fmol_h - charge.glu_recycle_fmol_h
        supply = replace(supply, amide=residual + opened / 3600.,
                         glul=glul.glutamine_fmol_h / 3600., ammonium_export=glul.ammonium_bath_fmol_h / 3600.,
                         uptake=supply.uptake * self.system_a + carriers.glutamine_fmol_h / 3600.,
                         glutamate_loss=supply.glutamate_loss + (gsh.glutamate_use_fmol_h
                                                                - carriers.glutamate_fmol_h) / 3600.,
                         glutamine_use=q_net / 3600. + fuel.Q_SHARE * mt,
                         glutamate_use=e_net / 3600. + fuel.E_SHARE * mt)
        base = metabolism.channel.base
        credit = self.replaced_atp * 3600 * base.other_cyt_atp_to_adp
        matrix_credit = self.replaced_matrix * 3600 * base.matrix_atp_to_adp
        adp = guan.atp_to_adp_fmol_h + folded.cyt_atp_to_adp_fmol_h + uri.atp_to_adp_fmol_h - credit
        amp = amino.atp_to_amp_fmol_h + guan.atp_to_amp_fmol_h + entry.atp_to_amp_fmol_h
        adp += marks.atp_to_adp_fmol_h + digested.atp_to_adp_fmol_h + pyr.atp_to_adp_fmol_h
        adp += ppp.atp_to_adp_fmol_h + hist.atp_to_adp_fmol_h
        adp += gsh.atp_to_adp_fmol_h + hbp.atp_to_adp_fmol_h + ready.stress.atp_to_adp_fmol_h
        # GDP recharge is charged through the actual NME reaction. Remove
        # the matching ATP proxy for cytosolic elongation only. The mt
        # translator still uses its original effective energy convention.
        adp += ready.capacity.atp_to_adp_u_h * vc / 1000 - elongation_gtp
        amp += charge.atp_to_amp_fmol_h + marks.atp_to_amp_fmol_h
        adp += ready.proteolysis.atp_to_adp_fmol_h
        adp += synthesis.atp_to_adp_fmol_h + ribo.atp_to_adp_fmol_h
        adp += folate.atp_to_adp_fmol_h + glul.atp_to_adp_fmol_h
        adp += recycle.atp_to_adp_fmol_h
        adp += nutrient_signal.atp_to_adp_fmol_h
        adp += ca.atp_to_adp_fmol_h + pump.atp_to_adp_fmol_h
        adp += vac.atp_to_adp_fmol_h
        adp += uptake.atp_to_adp_fmol_h
        adp += nad.atp_to_adp_fmol_h + caps.atp_to_adp_fmol_h
        adp += self.tracks.transferrin_atp_fmol_h(tracks, rapid_return_u_h=tf.readouts["tf_rapid_return_u_h"])
        adp += pts1.atp_to_adp_fmol_h * tagging
        amp += pts1.atp_to_amp_fmol_h * tagging
        amp += ready.proteolysis.atp_to_amp_fmol_h
        amp += ready.ligases.atp_to_amp_fmol_h
        matrix = folded.matrix_atp_to_adp_fmol_h - matrix_credit
        de[:5] = -(adp + amp), adp, amp, -matrix, matrix
        # MAT transfers a whole adenosyl group. ADK later recovers AMP
        # from adenosine and separately consumes one ATP to make ADP.
        sequestered = hist.atp_sequestered_fmol_h + nad.atp_sequestered_fmol_h + atp_polymerized
        de[0] -= sequestered
        de[2] += hist.amp_recovered_fmol_h + nad.amp_recovered_fmol_h + amp_return
        put(self.cost, adp + 2 * (amp + sequestered) + matrix)
        if expose:
            reads.update(folded.readouts)
            reads.update(vac.readouts)
            reads.update({f"endocytosis_{key}": value for key, value in uptake.readouts.items()})
            reads.update(endocytosis_tfrc_u_h=uptake.granted_u_h[0],
                         endocytosis_atp_fmol_h=uptake.atp_to_adp_fmol_h,
                         endocytosis_gtp_fmol_h=uptake.gtp_to_gdp_fmol_h,
                         srp_gtp_fmol_h=srp_cost)
            reads.update(pts1.readouts)
            for key in ("pts1_imported_u_h", "pts1_cytosolic_receptor_return_u_h", "pts1_grant"):
                reads[key] *= tagging
            reads["mtubulin_guanine_balance_fmol_h"] = (
                2 * self.tracks.fmol_per_u * (tracks.dstate_h[0] + g * x[self.tubulin][0])
                - tracks.gtp_bound_net_fmol_h - tracks.gdp_bound_net_fmol_h
            )
            reads.update(lectin_grant.readouts)
            reads.update(ready.mt_translation.readouts)
            reads.update(ready.early.readouts)
            reads.update(recycling_held_copies=ready.held, termination_scale=ready.termination)
            reads.update(ready.regulation.readouts)
            reads.update(carriers.readouts)
            reads.update(coat.readouts)
            reads.update(ready.transport.readouts)
            reads.update(ready.proteolysis.readouts)
            reads.update(ready.ligases.readouts)
            reads.update(self.pairs.readouts(
                x[self.paired], ready.pairing, x[self.acetyl][self.nta.client_slice][self.terminal_marks],
                ready.totals[self.pairs.terminal_indices] * self.c.copies_per_u,
            ))
            reads.update((f"cap_{key}", value) for key, value in ready.capping.readouts.items())
            reads.update((f"cap_{key}", value) for key, value in vars(caps).items())
            hazard = self.quality.multiplier(ready.partition)[self.quality.indices]
            reads.update(assembled_hazard_min=float(hazard.min()), assembled_hazard_max=float(hazard.max()))
            for i, base_name in enumerate("acgu"):
                reads[f"rrna_{base_name}tp_used_fmol_h"] = ntp[i]
                reads[f"rrna_{base_name}mp_recovered_fmol_h"] = ribo.nmp_fmol_h[i]
                reads[f"rna_{base_name}mp_boundary_fmol_h"] = makeup[i]
            reads.update((client.gene + "_proteasome_fmol_h", rate)
                         for client, rate in zip(self.degradation.clients, ready.proteolysis.processed_fmol_h, strict=True))
            reads.update(pre_surface_slc35f2_u=immature[0], pre_surface_glut1_u=immature[1],
                         slc35f2_inserted_u_h=first_pass[0], glut1_inserted_u_h=first_pass[1])
            reads.update(ready.respiration.readouts)
            reads.update(ready.capacity.readouts)
            reads.update(zip(self.amino.stages, x[self.aa], strict=True))
            reads.update(
                cyt_ctp_mM=ctp, cyt_cdp_mM=cdp, cyt_cmp_mM=cmp,
                cyt_ppi_mM=ppi_mM, ppa1_hydrolysis_fmol_h=hydrolyzed,
                cyt_ppi_net_release_fmol_h=guan.dstate_h[ppi] + g * x[self.purines][ppi] + hydrolyzed,
                ppa1_phosphate_to_buffer_fmol_h=2 * hydrolyzed,
                cda_ammonium_fmol_h=pyr.ammonium_fmol_h,
                bath_ammonium_mM=bath_nh4, glul_recovered_pmol=x[self.nitrogen_accounts][0],
                cda_nitrogen_pmol=x[self.nitrogen_accounts][1],
                ammonium_retained_pmol=(x[self.ammonium][0] * cells / 1000. - self.initial_nh4
                                         + x[self.nitrogen_accounts][2]),
                extra_atp_eq_fmol=x[self.cost][0],
                adenine_outside_energy_fmol=(self.chromatin.adenyl_equivalents(x[self.histones]) - self.adenyl_start
                                            + rna_a - self.rrna0[0] + pyridine_change + x[self.adenine_exchange][0]),
                pyridine_adenylate_fmol=pyridine_a, pyridine_net_fmol=pyridine_change,
                cyt_total_nad_h_fmol=self.nad.ref_nad + self.nad_adjust(x),
                ribosome_functional_copies=expr.total, rna_a_net_fmol=rna_a - self.rrna0[0],
                pentose_to_ribose_and_co2_pmol=x[self.ppp_out][0],
                hexose_to_hbp_triose_equivalents_pmol=x[self.hbp_out][0],
                glutamate_to_gsh_pmol=x[self.glu_to_gsh][0],
                translation_gtp_fmol_h=elongation_gtp, gtp_to_gdp_fmol_h=gtp_hydrolysis,
                gtp_elongation_factor=self.guan_model.elongation(x[self.purines], vc),
                opened_adp_net_fmol_h=adp, opened_amp_net_fmol_h=amp,
                opened_matrix_adp_net_fmol_h=matrix, former_bg_atp_fmol_h=credit + matrix_credit,
                explicit_amide_fmol_h=opened, other_amide_fmol_h=residual * 3600,
                charging_adjustment_fmol_h=(charge.atp_to_amp_fmol_h + amino.atp_to_amp_fmol_h
                                            - amino.glutamine_fmol_h),
                charging_speed_factor=min(self.amino.availability(x[self.aa]),
                                          self.charging.availability(x[self.charged])),
                charged_gln_net_fmol_h=q_net, charged_glu_net_fmol_h=e_net,
                min_nuclear_rna_copies=float(x[self.rna].min()),
            )
        return Changes(
            out, de, supply, reads,
            pgm=uri.pgm_to_g6p_fmol_h + ppp.g6p_fmol_h + ppp.hexose_change_fmol_h + hbp.hexose_phosphate_fmol_h,
            nadh=entry.nadh_formed_fmol_h + ppp.nadph_to_nadh_fmol_h,
            glucose=er.readouts["er_glucose_release_u_h"] * vc / 1000, surface=first_pass - insertion,
            triose=ppp.triose_change_fmol_h,
        )
