"""Local coordinate-type evidence. Does not infer ancestry or biological truth.

Large-figure thresholds are deliberately separate from type evidence. A typed
assembly difference may have an interval breakpoint; a core reversal may be
supported while a simple inversion remains unestablished.
"""
import hashlib
import re
from collections import defaultdict

OPS=re.compile(r'(\d+)([MIDNSHP=X])')
MATCH={'M','=','X'}
QOPS=MATCH|{'I','S'}
TOPS=MATCH|{'D','N'}


def interval(b,a):return b[a+'Start'],b[a+'End']
def span(bs,a):return min(b[a+'Start'] for b in bs),max(b[a+'End'] for b in bs)
def union(iv):
 end=total=0
 for s,e in sorted(iv):total+=max(0,e-max(s,end));end=max(end,e)
 return total

def overlap(a,b):return max(0,min(a[1],b[1])-max(a[0],b[0]))
def eligible(b,min_anchor=1000,min_mapq=20):return b.get('pafType') in (None,'','P','I') and min_mapq<=b.get('mapq',-1)<255 and b.get('identity_aligned',1) is not None and b.get('identity_aligned',1)>=.90 and min(b[a+'End']-b[a+'Start'] for a in ['upper','lower'])>=min_anchor

def cigar_segments(b):
 """Return target-forward operation endpoints; lower is strand-oriented."""
 cg=b.get('cigar');ut,uq=b['upperStart'],b['lowerStart'] if b['strand']=='+' else b['lowerLen']-b['lowerEnd']
 if not cg:
  if b['upperEnd']-ut != b['lowerEnd']-b['lowerStart']:raise ValueError('missing_CIGAR_for_unequal_span')
  cg=str(b['upperEnd']-ut)+'='
 chunks=OPS.findall(cg)
 if ''.join(n+op for n,op in chunks)!=cg:raise ValueError('invalid_CIGAR')
 result=[]
 for n,op in chunks:
  n=int(n)
  if not n or op in {'S','H','P','N'}:raise ValueError('unsupported_or_zero_CIGAR_operation')
  vt=ut+(n if op in TOPS else 0);vq=uq+(n if op in QOPS else 0)
  result.append(dict(n=n,op=op,t0=ut,t1=vt,q0=uq,q1=vq));ut,uq=vt,vq
 expected=b['lowerEnd'] if b['strand']=='+' else b['lowerLen']-b['lowerStart']
 if ut!=b['upperEnd'] or uq!=expected:raise ValueError('CIGAR_span_mismatch')
 return result

def physical_q(b,s,e):return [s,e] if b['strand']=='+' else [b['lowerLen']-e,b['lowerLen']-s]

def near_flank(b,side,matched_bp=100000):
 """CIGAR-exact nearest aligned pairs (= / X): suffix left, prefix right."""
 ops=cigar_segments(b);count=0
 selected=[]
 for op in reversed(ops) if side=='left' else ops:
  d=dict(op)
  if d['op'] in MATCH:
   take=min(d['n'],matched_bp-count)
   if side=='left':d['t0']=d['t1']-take;d['q0']=d['q1']-take
   else:d['t1']=d['t0']+take;d['q1']=d['q0']+take
   count+=take
  selected.append(d)
  if count==matched_bp:break
 if count<matched_bp:raise ValueError('insufficient_matched_flank')
 if any(x['op']=='M' for x in selected):raise ValueError('unknown_near_flank_identity')
 identity=sum(x['t1']-x['t0'] for x in selected if x['op']=='=')/count
 if identity<.90:raise ValueError('near_flank_aligned_identity_below_90pct')
 ts=min(o['t0'] for o in selected);te=max(o['t1'] for o in selected)
 qs=min(o['q0'] for o in selected);qe=max(o['q1'] for o in selected)
 return dict(line=b['pafLine'],upper=[ts,te],lower=physical_q(b,qs,qe),matched_bp=count,aligned_identity=identity,strand=b['strand'],original_upper=list(interval(b,'upper')),original_lower=list(interval(b,'lower')),trimmed_target_bp=(b['upperEnd']-b['upperStart'])-(te-ts))

def primary_chains(blocks,min_anchor=1000,max_gap=100000,min_mapq=20):
 groups=defaultdict(list)
 for b in blocks:
  if eligible(b,min_anchor,min_mapq):groups[b['pair'],b['upper'],b['lower'],b['strand']].append(b)
 chains=[]
 for key,bs in sorted(groups.items()):
  chain=[]
  for b in sorted(bs,key=lambda x:(x['upperStart'],x['upperEnd'],x['pafLine'])):
   good=bool(chain)
   if good:
    a=chain[-1];gaps=[b['upperStart']-a['upperEnd'],b['lowerStart']-a['lowerEnd'] if b['strand']=='+' else a['lowerStart']-b['lowerEnd']]
    good=all(-min(50,.01*min(x[axis+'End']-x[axis+'Start'] for x in [a,b]))<=g<=max_gap for axis,g in zip(['upper','lower'],gaps))
   if chain and not good:chains.append(chain);chain=[]
   chain.append(b)
  if chain:chains.append(chain)
 return chains

def competition(blocks,windows,exclude,min_competitor_bp=1000,reference=None,query=None,pair=None):
 """All supplied placements remain visible, including secondary/low MAPQ.

 Tiny <=50bp boundary contacts are reported, but not treated as an alternative
 placement of the structure. Larger overlapping supplied placements veto an
 unqualified simple event; they may still leave a directional core.
 """
 conflicts=[];touches=[]
 for b in blocks:
  if b['pafLine'] in exclude or pair is not None and b['pair']!=pair:continue
  if min(b[a+'End']-b[a+'Start'] for a in ['upper','lower'])<min_competitor_bp:continue
  hits={a:(max([overlap(interval(b,a),w[a]) for w in windows] or [0]) if (reference if a=='upper' else query) in (None,b[a]) else 0) for a in ['upper','lower']}
  if max(hits.values())>50:conflicts.append(dict(line=b['pafLine'],mapq=b['mapq'],tp=b.get('pafType'),strand=b['strand'],overlap_bp=hits))
  elif any(hits.values()):touches.append(dict(line=b['pafLine'],overlap_bp=hits))
 return conflicts,touches

def row(blocks,kind,status,reason,ref,qry,lines,**extra):
 b=blocks[0];key=f"{b['upper']}:{ref}:{b['lower']}:{qry}:{kind}:{lines}"
 event_id='local_'+hashlib.sha256(key.encode()).hexdigest()[:12]
 return dict(event_id=event_id,pair=b['pair'],pair_event_id=f"pair{b['pair']}:{event_id}",ref_chr=b['upper'],ref_start0=ref[0],ref_end0=ref[1],query_chr=b['lower'],query_start0=qry[0],query_end0=qry[1],type=kind,status=status,type_confidence='supported_in_supplied_alignment' if status=='TYPE_SUPPORTED' else 'directional_core_only' if status=='BOUNDARY_UNRESOLVED' else 'unresolved',formal_call=status=='TYPE_SUPPORTED',boundary_precision='interval_or_alignment_resolution;not_experimental_breakpoint',decision_reason=reason,core_paf_lines=lines,orientation=b['strand'],**extra)

def inversions(blocks,min_event=1000,flank_matches=100000,max_boundary_gap=1000000,min_mapq=20):
 result=[]
 for core in primary_chains(blocks,min_mapq=min_mapq):
  b=core[0];ts,te=span(core,'upper');qs,qe=span(core,'lower')
  opp=[x for x in blocks if eligible(x,min_mapq=min_mapq) and (x['pair'],x['upper'],x['lower'])==(b['pair'],b['upper'],b['lower']) and x['strand']!=b['strand']]
  lefts=[x for x in opp if x['upperStart']<ts and x['upperEnd']<te]
  rights=[x for x in opp if x['upperStart']>ts and x['upperEnd']>te]
  left=max(lefts,key=lambda x:x['upperEnd']) if lefts else None
  right=min(rights,key=lambda x:x['upperStart']) if rights else None
  # Forward runs without a local opposite background are ordinary alignments.
  if b['strand']=='+' and (not left or not right):continue
  missing=[];conflict=[];flanks=[];edges={};exclude={x['pafLine'] for x in core}
  for side,a in [('left',left),('right',right)]:
   if a is None:missing.append('missing_'+side+'_opposite_flank');continue
   exclude.add(a['pafLine'])
   try:flanks.append(dict(side=side,**near_flank(a,side,flank_matches)))
   except ValueError as exc:missing.append(side+'_'+str(exc))
   tg=ts-a['upperEnd'] if side=='left' else a['upperStart']-te
   if a['strand']=='+':qg=qs-a['lowerEnd'] if side=='left' else a['lowerStart']-qe
   else:qg=a['lowerStart']-qe if side=='left' else qs-a['lowerEnd']
   edges[side]=dict(flank_line=a['pafLine'],ref_gap=tg,query_gap=qg)
   if max(tg,qg)>max_boundary_gap:missing.append(side+'_remote_boundary')
   if min(tg,qg)<-50:missing.append(side+'_boundary_overlap_beyond_50bp')
  if left and right:
   qordered=left['lowerEnd']<=right['lowerStart'] if left['strand']=='+' else right['lowerEnd']<=left['lowerStart']
   if left['upperEnd']>right['upperStart'] or not qordered:conflict.append('opposite_flanks_not_collinear')
  core_comp,core_touch=competition(blocks,[dict(upper=list(interval(x,'upper')),lower=list(interval(x,'lower'))) for x in core],exclude,reference=b['upper'],query=b['lower'],pair=b['pair'])
  # Collinear weak placements confined to uncovered chain gaps are neutral;
  # an opposite-orientation placement inside the envelope is still complex.
  opposite_hole=[x for x in blocks if (x['pair'],x['upper'],x['lower'])==(b['pair'],b['upper'],b['lower']) and x['pafLine'] not in exclude and x['strand']!=b['strand'] and min(x[a+'End']-x[a+'Start'] for a in ['upper','lower'])>=1000 and (overlap(interval(x,'upper'),[ts,te])>50 or overlap(interval(x,'lower'),[qs,qe])>50)]
  existing={x['line'] for x in core_comp}
  core_comp.extend(dict(line=x['pafLine'],mapq=x['mapq'],tp=x.get('pafType'),strand=x['strand'],reason='opposite_direction_inside_core_envelope') for x in opposite_hole if x['pafLine'] not in existing)
  flank_comp,flank_touch=competition(blocks,flanks,exclude,reference=b['upper'],query=b['lower'],pair=b['pair'])
  if core_comp:conflict.append('competing_core_placements')
  if flank_comp:conflict.append('competing_near_flank_placements')
  if min(te-ts,qe-qs)<min_event:missing.append('below_requested_event_size')
  if core_comp:status='AMBIGUOUS';kind='ORIENTATION_CHANGE_UNRESOLVED'
  elif missing or conflict:status='BOUNDARY_UNRESOLVED';kind='REVERSE_CORE' if b['strand']=='-' else 'ORIENTATION_CORE'
  else:status='TYPE_SUPPORTED';kind='INV'
  result.append(row(core,kind,status,';'.join(conflict+missing) or 'opposite_local_background;CIGAR_exact_near_flanks;ordered_reverse_core', [ts,te],[qs,qe],[x['pafLine'] for x in core],core_orientation_supported=not bool(core_comp),local_context='relative_reversal_within_negative_background' if left and left['strand']=='-' else 'relative_reversal_within_positive_background' if left else 'background_unresolved',independent_event_count_claim=False,baseline_strand=left['strand'] if left and right and left['strand']==right['strand'] else None,boundary_status='unresolved' if missing or conflict else 'bracketed_intervals',left_flank_line=left['pafLine'] if left else None,right_flank_line=right['pafLine'] if right else None,flank_windows=flanks,boundary_gaps=edges,core_competitors=core_comp,flank_competitors=flank_comp,thresholds=dict(min_event_bp=min_event,flank_matched_bp=flank_matches,max_boundary_gap_bp=max_boundary_gap,small_contact_bp=50)))
 return result

def cigar_indels(blocks,min_event=1000,flank_matches=1000,compound_distance=100,min_mapq=20):
 """Single-sided CIGAR I/D; mixed nearby operations remain DELINS/unresolved."""
 result=[]
 for b in blocks:
  if not eligible(b,min_mapq=min_mapq):continue
  try:ops=cigar_segments(b)
  except ValueError:continue
  for i,o in enumerate(ops):
   if o['op'] not in {'I','D'} or o['n']<min_event:continue
   compound=[]
   # An opposite gap within 100 aligned bases means a replacement may explain
   # the net length. Do not label the large component a pure INS or DEL.
   for direction in [-1,1]:
    distance=0;j=i+direction
    while 0<=j<len(ops) and distance<=compound_distance:
     x=ops[j]
     if x['op'] in MATCH:distance+=x['n']
     elif x['op'] in {'I','D'} and x['op']!=o['op']:compound.append(j)
     j+=direction
   left=sum(x['n'] for x in ops[:i] if x['op'] in MATCH)
   right=sum(x['n'] for x in ops[i+1:] if x['op'] in MATCH)
   # Restrict support to the immediate collinear alignment neighborhood.
   nearleft=0
   for x in reversed(ops[:i]):
    if x['op'] not in MATCH:break
    nearleft+=x['n']
   nearright=0
   for x in ops[i+1:]:
    if x['op'] not in MATCH:break
    nearright+=x['n']
   ref=[o['t0'],o['t1']];qry=physical_q(b,o['q0'],o['q1'])
   windows=[dict(upper=[max(b['upperStart'],o['t0']-flank_matches),min(b['upperEnd'],o['t1']+flank_matches)],lower=physical_q(b,max(ops[0]['q0'],o['q0']-flank_matches),min(ops[-1]['q1'],o['q1']+flank_matches)))]
   competitors,touches=competition(blocks,windows,{b['pafLine']},reference=b['upper'],query=b['lower'],pair=b['pair'])
   identities=[]
   for sideops in [list(reversed(ops[:i])),ops[i+1:]]:
    used=equal=0;unknown=False
    for x in sideops:
     if x['op'] not in MATCH:break
     take=min(flank_matches-used,x['n']);used+=take
     if x['op']=='=':equal+=take
     if x['op']=='M':unknown=True
     if used==flank_matches:break
    identities.append(None if unknown or not used else equal/used)
   reasons=[]
   if any(v is None or v<.90 for v in identities):reasons.append('unknown_or_low_local_aligned_identity')
   if compound:reasons.append('nearby_opposite_CIGAR_gap_replacement_possible')
   if min(nearleft,nearright)<flank_matches:reasons.append('insufficient_immediate_matched_flanks')
   if competitors:reasons.append('competing_local_placements')
   kind='INS' if o['op']=='I' else 'DEL'
   if compound:kind='DELINS_UNRESOLVED'
   status='TYPE_SUPPORTED' if not reasons else 'AMBIGUOUS'
   result.append(row([b],kind,status,';'.join(reasons) or 'single_sided_CIGAR_operation;unique_local_matched_flanks',ref,qry,[b['pafLine']],boundary_status='alignment_operation' if not reasons else 'unresolved',operation=o['op'],operation_index=i,size_bp=o['n'],reference_relative_polarity='query_relative_to_reference',near_left_matched_bp=nearleft,near_right_matched_bp=nearright,local_flank_aligned_identities=identities,competitors=competitors,compound_operation_indexes=compound,thresholds=dict(min_event_bp=min_event,immediate_matched_flank_bp=flank_matches,compound_distance_matched_bp=compound_distance)))
 return result


def gap_pairs(blocks,min_event=1000,min_mapq=20):
 """Exact zero on one axis is needed for a pure anchor-gap INS/DEL type.

 Both positive gaps are replacement/unresolved even when their net differs.
 Size cutoffs only select scope; they do not alter the allowed residual gap.
 """
 result=[];groups=defaultdict(list)
 for b in blocks:groups[b['pair'],b['upper'],b['lower']].append(b)
 for key in sorted(groups):
  bs=groups[key]
  bs=sorted(bs,key=lambda x:(x['upperStart'],x['upperEnd'],x['pafLine']))
  for a,b in zip(bs,bs[1:]):
   if a['strand']!=b['strand']:continue
   tg=b['upperStart']-a['upperEnd'];qg=b['lowerStart']-a['lowerEnd'] if a['strand']=='+' else a['lowerStart']-b['lowerEnd']
   if max(tg,qg)<min_event:continue
   ref=[a['upperEnd'],b['upperStart']]
   qry=sorted([a['lowerEnd'],b['lowerStart']] if a['strand']=='+' else [b['lowerEnd'],a['lowerStart']])
   ref=sorted(ref)
   reasons=[]
   if not all(eligible(x,min_mapq=min_mapq) for x in [a,b]):reasons.append('weak_or_secondary_flank')
   if min(tg,qg)<0:reasons.append('overlap_or_noncollinear_flanks')
   if min(tg,qg)>0:reasons.append('both_axes_positive_gap_not_single_indel')
   competitors=[]
   if min(tg,qg)>=0:
    windows=[dict(upper=[a['upperEnd']-1000,b['upperStart']+1000],lower=[qry[0]-1000,qry[1]+1000])]
    competitors,touches=competition(blocks,windows,{a['pafLine'],b['pafLine']},reference=b['upper'],query=b['lower'],pair=b['pair'])
    if competitors:reasons.append('competing_local_placements')
   kind='INS' if qg>tg else 'DEL'
   if min(tg,qg)>0:kind='DELINS_UNRESOLVED'
   if min(tg,qg)<0 or tg==qg:kind='GAP_UNRESOLVED'
   status='TYPE_SUPPORTED' if not reasons else 'AMBIGUOUS'
   result.append(row([a],kind,status,';'.join(reasons) or 'zero_gap_on_one_axis;collinear_unique_flanks',ref,qry,[a['pafLine'],b['pafLine']],size_bp=abs(qg-tg),ref_gap_bp=tg,query_gap_bp=qg,net_query_minus_ref_bp=qg-tg,boundary_status='anchor_intervals;not_base_exact',reference_relative_polarity='query_relative_to_reference',competitors=competitors,thresholds=dict(min_event_bp=min_event,pure_indel_other_axis_gap_bp=0)))
 return result


def assess_fusion_scope(blocks,complete_genome_competition=False):
 """Partner switching alone never becomes a FUSION assertion."""
 partners_by_pair=defaultdict(lambda:defaultdict(set))
 for b in blocks:
  if eligible(b):partners_by_pair[b['pair']][b['lower']].add(b['upper'])
 partitioned={str(pair):{k:sorted(v) for k,v in sorted(partners.items())} for pair,partners in sorted(partners_by_pair.items())}
 # Preserve the historical single-pair field without pooling unrelated genomes.
 partners=next(iter(partitioned.values())) if len(partitioned)==1 else {}
 if not complete_genome_competition:
  return dict(type='FUSION',status='NOT_EVALUATED',formal_call=False,reason='selected_homologous_chromosome_PAF_lacks_complete_partner_competition',partners=partners,partners_by_pair=partitioned)
 return dict(type='FUSION',status='UNDETERMINED',formal_call=False,reason='partner_switch_insufficient_to_distinguish_fusion_translocation_chimera_or_duplication',partners=partners,partners_by_pair=partitioned)
