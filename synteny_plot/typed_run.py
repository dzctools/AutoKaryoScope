"""Experimental CLI adapter for type-safe native-PAF coordinate evidence."""
import csv
import hashlib
import json
from collections import Counter,defaultdict
from pathlib import Path

from . import __version__
from .display_policy import project_record
from .paf import iter_paf_records,paf_role_matches
from .sv import classify_basic_sv
from .sv_models import SVEvent
from .local_sv_types import cigar_segments


def _key(b):
    return tuple(b[k] for k in ('pair','upper','lower','upperStart','upperEnd','lowerStart','lowerEnd','strand'))


def _write(path,records,fields):
    with path.open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fields,delimiter='\t',lineterminator='\n');w.writeheader()
        for r in records:
            w.writerow({k:json.dumps(r[k],separators=(',',':'),ensure_ascii=True) if isinstance(r.get(k),(dict,list)) else r.get(k,'') for k in fields})


def call_and_report(pafs,records_all,records_kept,labels,displayed,args,prefix):
    """Read CG evidence independently of drawing filters. Refuse axis guessing."""
    profile=dict(min_event_bp=args.typed_min_event_size,min_mapq=args.typed_min_mapq,
                 inv_flank_bp=args.typed_inv_flank_bp,indel_immediate_flank_bp=1000,
                 aligned_identity=.90,boundary_contact_bp=50)
    report=dict(schema='autokys.typed_sv.v1',version=__version__,mode='typed-experimental',
                method='local_coordinate_types_and_single_sided_CIGAR',profile=profile,
                input_scope='selected_native_PAF_before_plot_filters',
                coordinate_system='native 0-based half-open;reference=target;query=lower assembly',
                requested_event_input=args.event_input,
                warning='Experimental research evidence;thresholds are not calibrated across species;no biological truth or ancestry claim.',
                pairs=[],status='running')
    output=Path(str(prefix)+'.typed_sv_run.json')
    display_index=defaultdict(list)
    for b in displayed:
        display_index[_key(b)].append(b)
        b.update(displayStatus='normal',assessmentStatus='NOT_CALLED',assessmentReasons=[],biologicalNormality='not_asserted')
    rows=[];events=[]
    try:
        for i,path in enumerate(pafs):
            path=Path(path);ref={r['seq_id']:r['length'] for r in records_all[i]};qry={r['seq_id']:r['length'] for r in records_all[i+1]}
            selected_ref={r['seq_id'] for r in records_kept[i]};selected_qry={r['seq_id'] for r in records_kept[i+1]}
            blocks=[];explicit=0;validated=0
            for lineno,r in iter_paf_records(path):
                normal,reversed_roles=paf_role_matches(r,ref,qry)
                if not normal:
                    raise ValueError(f'Typed SV PAF {path}:{lineno}: native target must match the reference genome and query the lower genome; reversed or mismatched roles are not converted.')
                if reversed_roles and not args.typed_confirm_target_query:
                    raise ValueError(f'Typed SV PAF {path}:{lineno}: names/lengths cannot prove target/query roles. Use distinct sequence IDs, or explicitly assert native roles with --typed-confirm-target-query.')
                explicit+=int(reversed_roles);validated+=1
                if r['tname'] not in selected_ref or r['qname'] not in selected_qry:continue
                for key,prefix_tag in [('tp','tp:A:'),('cg','cg:Z:')]:
                    values=[t for t in r['tags'] if t.startswith(key+':')]
                    if len(values)>1 or values and not values[0].startswith(prefix_tag):
                        raise ValueError(f'Typed SV PAF {path}:{lineno}: duplicate or malformed {key} tag')
                tags={t.split(':',2)[0]:t.split(':',2)[2] for t in r['tags'] if t.count(':')>=2}
                if not tags.get('cg'):raise ValueError(f'Typed SV PAF {path}:{lineno}: cg CIGAR is required; generate PAF with minimap2 -c --eqx.')
                blocks.append(dict(pair=i,upper=r['tname'],upperLen=r['tlen'],upperStart=r['tstart'],upperEnd=r['tend'],lower=r['qname'],lowerLen=r['qlen'],lowerStart=r['qstart'],lowerEnd=r['qend'],strand=r['strand'],mapq=r['mapq'],pafType=tags.get('tp'),pafLine=lineno,cigar=tags['cg']))
            classified=classify_basic_sv(blocks,min_event_bp=profile['min_event_bp'],min_mapq=profile['min_mapq'],inv_flank_bp=profile['inv_flank_bp'])
            pair_rows=[];by_line={b['pafLine']:b for b in blocks}
            anchor_assessments=[]
            for b in blocks:
                ops=cigar_segments(b);denominator=sum(x['n'] for x in ops if x['op'] in {'=','X'});identity=None if not denominator or any(x['op']=='M' for x in ops) else sum(x['n'] for x in ops if x['op']=='=')/denominator
                reasons=[]
                if b['pafType'] not in (None,'','P','I'):reasons.append('secondary_or_unknown_placement_not_support')
                if b['mapq']==255:reasons.append('unavailable_mapq')
                elif b['mapq']<profile['min_mapq']:reasons.append('below_typed_min_mapq')
                if identity is None:reasons.append('unknown_aligned_identity')
                elif identity<.90:reasons.append('aligned_identity_below_90pct')
                if min(b['upperEnd']-b['upperStart'],b['lowerEnd']-b['lowerStart'])<1000:reasons.append('below_min_anchor_span')
                if reasons:anchor_assessments.append(dict(event_id=f'anchor_{b["pafLine"]}',type='UNCLASSIFIED',status='NOT_EVALUATED',formal_call=False,ref_chr=b['upper'],ref_start0=b['upperStart'],ref_end0=b['upperEnd'],query_chr=b['lower'],query_start0=b['lowerStart'],query_end0=b['lowerEnd'],orientation=b['strand'],core_paf_lines=[b['pafLine']],decision_reason=';'.join(reasons),boundary_precision='not_assessed',method='anchor_eligibility'))
            for record in [*anchor_assessments,*classified['events']]:
                if record.get('pair', i) != i:
                    raise ValueError('Typed classifier returned a record from a different pair')
                r=project_record(dict(record,pair=i,reference=labels[i],query=labels[i+1],mode='typed-experimental',method=record.get('method') or ('local_inversion' if 'baseline_strand' in record else 'CIGAR_I_D' if 'operation' in record else 'anchor_gap'),profile=profile))
                r['pair_event_id']=f'pair{i}:'+r['event_id']
                r['event_id']=f'TYPED_pair{i}_'+r['event_id'];rows.append(r);pair_rows.append(r)
                support=[]
                for line in r['core_paf_lines']:
                    native=by_line[line]
                    for b in display_index.get(_key(native),[]):
                        b['assessmentStatus']=r['assessmentStatus']
                        if r['decision_reason'] not in b['assessmentReasons']:b['assessmentReasons'].append(r['decision_reason'])
                        if id(b) not in {id(x) for x in support}:support.append(b)
                if r['displayStatus']!='sv':continue
                evidence=dict(status='TYPE_SUPPORTED',formal_call=True,reason=r['decision_reason'],
                              mode='typed-experimental',method=r['method'],profile=profile,
                              boundary_precision=r['boundary_precision'],typed_record=r)
                e=SVEvent(r['type'],i,r['ref_chr'],r['ref_start0'],r['query_chr'],r['query_start0'],
                          r.get('size_bp',r['ref_end0']-r['ref_start0']),support_blocks=support,
                          description='Experimental supported coordinate type;not biological validation',
                          evidence=evidence,ref_interval=[r['ref_start0'],r['ref_end0']],qry_interval=[r['query_start0'],r['query_end0']])
                e.event_id=r['event_id'];events.append(e)
            report['pairs'].append(dict(pair=i,reference=labels[i],query=labels[i+1],paf=str(path),paf_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),validated_records=validated,selected_records=len(blocks),role_basis='explicit_user_declaration_for_ambiguous_names_lengths' if explicit else 'native_names_and_lengths',explicit_role_records=explicit,assessment_counts=dict(Counter(r['status'] for r in pair_rows)),supported_type_counts=dict(Counter(r['type'] for r in pair_rows if r['formal_call'])),assessmentStatus='EVIDENCE_AVAILABLE' if blocks else 'NOT_EVALUATED',fusion=classified['fusion']))
        report.update(status='completed',decision_records=len(rows),supported_records=len(events),
                      records_with_displayed_support=sum(bool(e.support_blocks) for e in events))
        fields=['event_id','pair_event_id','pair','reference','query','mode','method','profile','type','status','assessmentStatus','formal_call','displayStatus','displayType','biologicalNormality','ref_chr','ref_start0','ref_end0','query_chr','query_start0','query_end0','orientation','baseline_strand','core_paf_lines','left_flank_line','right_flank_line','boundary_precision','decision_reason','details_json']
        export=[dict(r,details_json={k:v for k,v in r.items() if k not in fields}) for r in rows]
        _write(Path(str(prefix)+'.typed_sv_decisions.tsv'),export,fields)
        Path(str(prefix)+'.typed_sv_records.json').write_text(json.dumps(dict(schema='autokys.typed_sv_records.v1',mode='typed-experimental',profile=profile,records=rows),indent=2)+'\n')
    except (ValueError,OSError) as exc:
        report.update(status='failed',error=str(exc),decision_records=0,supported_records=None)
        raise
    finally:
        output.write_text(json.dumps(report,indent=2)+'\n')
    return events
