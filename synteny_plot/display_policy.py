"""Conservative display is not a biological normality assertion."""

SUPPORTED_TYPES={'INV','FRAG_INV','INS','DEL'}
STRICT_REASONS={'bracketed_reverse_chain'}


def project_record(record):
    r=dict(record)
    evidence=r.get('evidence') or {}
    kind=str(r.get('type') or r.get('sv_type') or '').upper()
    assessment=str(r.get('assessmentStatus') or r.get('status') or evidence.get('status') or 'UNKNOWN').upper()
    # A net anchor-gap difference is not proof of a pure insertion/deletion.
    # Only the legacy bracketed INV route has a candidate display exemption.
    directional_github = (kind in {'INV','FRAG_INV'} and assessment == 'CANDIDATE'
                        and evidence.get('reason') == 'github_direction_vote'
                        and evidence.get('source') == 'github_direction_vote'
                        and evidence.get('formal_call') is False)
    native_paf_direct = (kind == 'INV' and assessment == 'CANDIDATE'
                         and evidence.get('reason') == 'native_paf_strand_direct'
                         and evidence.get('source') == 'native_paf_strand_direct'
                         and evidence.get('direction_basis') == 'raw_paf_column5'
                         and evidence.get('formal_call') is False)
    strict=(kind=='INV' and assessment=='CANDIDATE' and evidence.get('reason') in STRICT_REASONS
            and evidence.get('mapping_scope')=='retained_anchors_only')
    strict = strict or (kind == 'INV' and assessment == 'CANDIDATE' and
                        evidence.get('reason') == 'sequence_verified_reverse_gap' and
                        evidence.get('mapping_scope') == 'bracketed_assembly_sequences')
    typed=(assessment=='TYPE_SUPPORTED' and r.get('formal_call',evidence.get('formal_call')) is True)
    screen=(kind=='INV_LIKE' and assessment=='CANDIDATE' and evidence.get('reason')=='bracketed_primary_core'
            and evidence.get('mapping_scope')=='retained_anchors_only' and evidence.get('formal_call') is False)
    supported=screen or directional_github or native_paf_direct or kind in SUPPORTED_TYPES and (strict or typed)
    r.update(displayStatus='sv' if supported else 'normal',
             displayType=kind if supported else 'UNCLASSIFIED',
             assessmentStatus=assessment,
             displayReason='inversion_screen_unresolved_breakpoints' if screen else 'supported_local_type_evidence' if supported else
                           'no_supported_type_decoration;native_alignment_only',
             biologicalNormality='not_asserted')
    return r


def _support_key(block):
    return [block.get(k) for k in ('pair','upper','upperStart','upperEnd',
                                  'lower','lowerStart','lowerEnd','strand')]


def display_evidence(record, block):
    """Small, coordinate-bound display qualification, not biological confidence."""
    p=project_record(record)
    e=record.get('evidence') or {}
    return dict(record=dict(type=p.get('type') or p.get('sv_type'),
                            status=p['assessmentStatus'],
                            formal_call=record.get('formal_call',e.get('formal_call')),
                            evidence={k:e.get(k) for k in ('reason','mapping_scope','formal_call','source','direction_basis')}),
                supportKey=_support_key(block))


def _associated_event(block, record):
    """Verify a legacy payload association before backfilling its qualification."""
    if record.get('pair') != block.get('pair'):
        return False
    if record.get('ref_chr') != block.get('upper') or record.get('qry_chr') != block.get('lower'):
        return False
    ev=record.get('evidence') or {}
    strand=ev.get('strand') or (ev.get('typed_record') or {}).get('orientation')
    if strand is not None and strand != block.get('strand'):
        return False
    for axis, prefix in [('upper','ref'),('lower','qry')]:
        a,b=record.get(prefix+'_start'),record.get(prefix+'_end')
        lo,hi=block.get(axis+'Start'),block.get(axis+'End')
        if any(v is None for v in (a,b,lo,hi)) or a>b or lo>=hi:
            return False
        # INV decoration belongs only to the core support, never a broad stale
        # alignment merely overlapping it. For CIGAR I/D the small event (or
        # point) is instead contained in its supporting whole alignment.
        kind=str(record.get('sv_type') or record.get('type') or '').upper()
        if kind in {'INV','INV_LIKE'}:
            if not a<=lo<hi<=b:return False
        elif not lo<=a<=b<=hi:
            return False
    return True


def project_block(block, events=()):
    """Recheck attached or imported display fields through the event policy."""
    b=dict(block)
    b.setdefault('assessmentStatus','NOT_EVALUATED')
    kind=str(b.get('svType') or '').upper()
    proof=b.get('svDisplayEvidence')
    if not isinstance(proof,dict) and b.get('displayStatus')=='sv':
        ids=set(b.get('svEventIds') or [])
        for e in events:
            if (e.get('event_id') in ids and
                str(e.get('sv_type') or e.get('type') or '').upper()==kind and
                project_record(e)['displayStatus']=='sv' and _associated_event(b,e)):
                proof=display_evidence(e,b)
                break
    supported=False
    policy=None
    if isinstance(proof,dict) and isinstance(proof.get('record'),dict):
        key=_support_key(b)
        policy=project_record(proof['record'])
        supported=(b.get('displayStatus')=='sv' and None not in key and
                   proof.get('supportKey')==key and policy['displayStatus']=='sv' and
                   policy['displayType']==kind and
                   policy['assessmentStatus']==str(b['assessmentStatus']).upper())
    had_type='displayType' in b or b.get('displayStatus')=='sv'
    had_reason='displayReason' in b or b.get('displayStatus')=='sv'
    b.update(displayStatus='sv' if supported else 'normal',
             svType=kind if supported else 'UNCLASSIFIED',
             biologicalNormality='not_asserted')
    if supported:
        b.update(displayType=kind,displayReason=policy['displayReason'],svDisplayEvidence=proof)
    else:
        # Ordinary alignments need no repeated proof/reason payload. Clear any
        # stale values without inflating every unclassified block's schema.
        b.pop('svDisplayEvidence',None)
        if had_type:b['displayType']='UNCLASSIFIED'
        if had_reason:b['displayReason']='no_supported_type_decoration;native_alignment_only'
    return b


def add_audit_display_status(audit):
    for r in audit.get('records',[]):
        r.update(displayStatus='normal',assessmentStatus=r['status'],
                 biologicalNormality='not_asserted')
    return audit


def apply_audit_to_blocks(blocks,audit):
    """Match audit causes by native geometry; preserve record order and predicates."""
    from collections import defaultdict

    for b in blocks:
        b.update(displayStatus='normal',assessmentStatus='NOT_CALLED',
                 assessmentStatuses=[],assessmentReasons=[],biologicalNormality='not_asserted')
    # Most input-quality observations name one exact anchor. Looking up that
    # geometry avoids scanning the entire comparison for each observation.
    anchors = None
    grouped = {}
    seen_uncertain_scopes = set()
    fields = ('pair', 'upper', 'lower')

    def group_candidates(record):
        keys = tuple(k for k in fields if k in record)
        if not keys:
            return blocks
        if keys not in grouped:
            buckets = defaultdict(list)
            for block in blocks:
                buckets[tuple(block[k] for k in keys)].append(block)
            grouped[keys] = buckets
        try:
            return grouped[keys].get(tuple(record[k] for k in keys), ())
        except TypeError:
            # Unhashable constraint values still use the original comparisons.
            return blocks

    for r in audit.get('records',[]):
        if r.get('status')=='CANDIDATE':continue
        if (r.get('status') == 'UNCERTAIN' and not r.get('anchor')
                and not r.get('ref_interval') and not r.get('qry_interval')):
            # UNCERTAIN is sticky. Reapplying the same whole-scope reason
            # cannot change status, first-seen reason order, or any later tag.
            # Keep every audit row; skip only its redundant block update.
            try:
                signature = (tuple((k, r[k]) for k in fields if k in r), r['reason'])
                if signature in seen_uncertain_scopes:
                    continue
                seen_uncertain_scopes.add(signature)
            except (KeyError, TypeError):
                pass
        a = r.get('anchor')
        candidates = None
        if (isinstance(a, dict) and isinstance(a.get('upper'), list)
                and isinstance(a.get('lower'), list)
                and len(a['upper']) == len(a['lower']) == 3):
            if anchors is None:
                anchors = defaultdict(list)
                for b in blocks:
                    key = (b['upper'], b['upperStart'], b['upperEnd'],
                           b['lower'], b['lowerStart'], b['lowerEnd'])
                    anchors[key].append(b)
            try:
                candidates = anchors.get(tuple(a['upper'] + a['lower']), ())
            except TypeError:
                pass
        if candidates is None:
            candidates = group_candidates(r)
        for b in candidates:
            if any(k in r and r[k]!=b[k] for k in fields):continue
            if a and (a.get('upper')!=[b['upper'],b['upperStart'],b['upperEnd']] or
                      a.get('lower')!=[b['lower'],b['lowerStart'],b['lowerEnd']]):continue
            ri,qi=r.get('ref_interval'),r.get('qry_interval')
            if ri and not (b['upperStart']<ri[1] and b['upperEnd']>ri[0]):continue
            if qi and not (b['lowerStart']<qi[1] and b['lowerEnd']>qi[0]):continue
            if r['status'] not in b['assessmentStatuses']:b['assessmentStatuses'].append(r['status'])
            if r['reason'] not in b['assessmentReasons']:b['assessmentReasons'].append(r['reason'])
            b['assessmentStatus']='UNCERTAIN' if 'UNCERTAIN' in b['assessmentStatuses'] else r['status']
    return blocks
