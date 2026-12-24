"""Completeness check for the deck builders.

Every species that a source deck emits (initial - background > tol, i.e. a fire excess) must reach the deck being
built: either it is handled by the builder's mapping, or it is listed as accepted with a reason.  Anything else is a
silent loss of emissions, so require_mapped() raises UnmappedEmission naming the species and amounts.

Used by WilliamsFlatsTranslation/build_williamsflats_decks.py, PublishedPlumesTranslation/build_plume_decks.py,
CB6r5Translation/build_cb6r5_decks.py (case_entries; shared by build_mech_decks.py and MozGCTranslation/pure.py),
MCMTranslation/build_mcm_decks.py and NEIVATranslation/build_neiva_decks.py.

    import mapping_check as mc
    notes = mc.require_mapped('build_x', 'Case_MECH', {name: (init, bg)}, handled={...},
                              accepted={'IVOC8': 'no AERO7 species for C* >= 1e4'})
"""

TOL = 1e-6          # ppb
ALWAYS_HANDLED = ('O2', 'N2', 'OffGas')     # carried by every builder from the template deck


class UnmappedEmission(Exception):
    pass


def emitted(values, tol=TOL):
    """{name: (init, bg)} -> {name: init - bg} for the species with a fire excess"""
    return {n: v[0] - v[1] for n, v in values.items() if v[0] - v[1] > tol}


def require_mapped(builder, target, values, handled, accepted=None, tol=TOL):
    """raise UnmappedEmission if an emitted species is neither handled nor accepted;
    return notes for the accepted ones that are emitted"""
    accepted = accepted or {}
    em = emitted(values, tol)
    lost = [n for n in em if n not in handled and n not in accepted and n not in ALWAYS_HANDLED]
    if lost:
        raise UnmappedEmission('%s -> %s: emitted species with no mapping (excess ppb): %s. Map them, or list them as '
                               'accepted with a reason.' % (builder, target, ', '.join('%s %.4g' % (n, em[n]) for n in lost)))
    return ['%s: %s (excess %.4g ppb) not mapped: %s' % (target, n, em[n], accepted[n]) for n in em
            if n in accepted and n not in handled]
