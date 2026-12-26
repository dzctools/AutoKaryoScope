"""Readable configuration provenance without changing scientific defaults."""
import argparse
import json
import math
from pathlib import Path

from .asa import RETENTION_METHODS, SYNTENY_GUIDED, SEARCH_METHODS, BUDGET_METHODS

INACTIVE = frozenset({
    'tune_workers','auto_rounds','auto_min_block_values','auto_min_identity_values',
    'auto_min_mapq_values','auto_min_pair_blocks_values','auto_max_bottom_per_top_values',
    'auto_min_pair_aln_values','fill_mode_block_threshold','final_min_pair_blocks',
    'final_keep_top_partners','final_min_block_ratio','final_min_fill_rate',
    'final_dominant_min_blocks',
})
BASIC = frozenset({
    'help','help_all','version','genomes','genome_labels','pafs','outdir','prefix',
    'config','write_config_template','preset','threads','min_chr_len','seed','order',
    'filter_method','min_reduction','protection','asa_method','guided_local_recovery','auto_tune_paf','min_block','max_partners_per_chr','clean_weak_pairs','block','block_limit','block_strategy','max_blocks','sv_caller','feature_bed','centromeres',
    'explain_config','print_effective_config',
    'sv_caller_file','sv_caller_file_format',
    'sv_query_hap2','pav_dir',
})
MANUAL_FILTERS = frozenset({'min_block','min_mapq','min_identity','min_pair_aln','min_pair_blocks','max_bottom_per_top'})
DISPLAY = frozenset({'width','height','margin_left','margin_right','top_y','row_gap','bar_height',
                     'gap_ratio','curvature','link_opacity','min_line_width','max_line_width',
                     'wide_ribbon_threshold','order','turn','title'})


def configure_help(parser, full=False):
    """Reduce default help only: every existing option remains parseable."""
    for action in parser._actions:
        if not hasattr(action,'_autokys_original_help'):
            action._autokys_original_help=action.help
        original=action._autokys_original_help
        action.help=original if full or action.dest in BASIC else argparse.SUPPRESS
    parser.epilog=('Use --help-all for advanced/compatibility options. '
                   'Use --explain-config or --print-effective-config to inspect sources and activation scopes. '
                   'Subcommands: overview, region, region-plate, annotate and centromere-*; append --help to one command.')


def resolve_optimizer(user_config):
    """Explicit advanced schedule; no ratio implies the historical defaults."""
    advanced=user_config.get('advanced',{})
    if not isinstance(advanced,dict) or set(advanced)-{'optimizer'}:
        raise ValueError("Config 'advanced' accepts only an 'optimizer' object")
    spec=advanced.get('optimizer',{})
    if not isinstance(spec,dict):raise ValueError("advanced.optimizer must be an object")
    allowed={'rounds','start_temperature','cooling','end_temperature_ratio'}
    if set(spec)-allowed:raise ValueError('Unknown advanced.optimizer key(s): '+', '.join(sorted(set(spec)-allowed)))
    if 'cooling' in spec and 'end_temperature_ratio' in spec:
        raise ValueError('Choose advanced.optimizer.cooling OR end_temperature_ratio, not both')
    rounds=spec.get('rounds',200);temp=spec.get('start_temperature',5.0)
    if isinstance(rounds,bool) or not isinstance(rounds,int) or rounds<=0:raise ValueError('advanced.optimizer.rounds must be a positive integer')
    if isinstance(temp,bool) or not isinstance(temp,(int,float)) or not math.isfinite(temp) or temp<=0:raise ValueError('advanced.optimizer.start_temperature must be finite and positive')
    cooling=spec.get('cooling',.97);formula=None
    if 'end_temperature_ratio' in spec:
        ratio=spec['end_temperature_ratio']
        if isinstance(ratio,bool) or not isinstance(ratio,(int,float)) or not math.isfinite(ratio) or not 0<ratio<=1:
            raise ValueError('advanced.optimizer.end_temperature_ratio must be in (0,1]')
        if rounds==1 and ratio!=1:
            raise ValueError('With one proposal the final proposal is the first: end_temperature_ratio must equal 1')
        cooling=ratio**(1.0/(rounds-1)) if rounds>1 else 1.0
        formula='cooling = end_temperature_ratio ** (1 / (rounds - 1)); rounds=1 requires ratio=1'
    if isinstance(cooling,bool) or not isinstance(cooling,(int,float)) or not math.isfinite(cooling) or not 0<cooling<=1:
        raise ValueError('advanced.optimizer.cooling must be finite and in (0,1]')
    values=dict(optimizer_rounds=rounds,optimizer_start_temp=float(temp),optimizer_cooling=float(cooling))
    meta=dict(rounds=dict(value=rounds,source='advanced.optimizer.rounds' if 'rounds' in spec else 'heuristic_default'),
              start_temperature=dict(value=float(temp),source='advanced.optimizer.start_temperature' if 'start_temperature' in spec else 'heuristic_default',unit='absolute heuristic score units; not physical temperature'),
              cooling=dict(value=float(cooling),source='derived' if formula else 'advanced.optimizer.cooling' if 'cooling' in spec else 'heuristic_default',formula=formula),
              scheduled_end_temperature_ratio=dict(value=cooling**(rounds-1),formula='cooling ** (rounds - 1)',interpretation='Last nominal proposal in an uninterrupted multivariate phase; early stop/rollback changes the executed schedule'),
              scheduled_end_temperature=dict(value=temp*cooling**(rounds-1),formula='start_temperature * cooling ** (rounds - 1)'),
              proposal_temperature='Proposal r (1-based) uses T0 * cooling ** (r - 1); acceptance denominator uses max(T,1e-6). Round 0 is the initial state, not a proposal.',
              calibration='Defaults 200/5/0.97 are implementation heuristics, not established optimal cross-species settings.')
    meta['requested']=dict(spec)
    return values,meta


def explicit_destinations(parser,argv):
    """Recognize accepted long abbreviations and attached short-option values."""
    flags={flag:action.dest for action in parser._actions for flag in action.option_strings}
    destinations=set()
    for token in argv:
        if token=='--':break
        option=token.split('=',1)[0]
        if option in flags:
            destinations.add(flags[option])
        elif option.startswith('--') and parser.allow_abbrev:
            matches={dest for flag,dest in flags.items() if flag.startswith(option)}
            if len(matches)==1:destinations.update(matches)
        elif option.startswith('-') and not option.startswith('--'):
            matches={dest for flag,dest in flags.items() if len(flag)==2 and option.startswith(flag)}
            if len(matches)==1:destinations.update(matches)
    return destinations


def activation(dest,args):
    if dest in INACTIVE:return dict(active=False,status='deprecated_noop',reason='Accepted for old commands; has no effect in this version')
    if dest == "filter_method":
        return dict(active=True, status="filter_selection", reason="Resolved selector before drawing")
    if dest in ("min_reduction", "protection"):
        return dict(active=args.asa_method in BUDGET_METHODS, status="evidence_budget",
                    reason="Soft reduction goal and hard evidence locks for ml or coverage-greedy")
    if args.asa_method in ("none", *BUDGET_METHODS) and dest in {
            "max_partners_per_chr", "partner_cap_mode", "final_noise_filter",
            "final_noise_continuity_gap", "final_noise_borderline_ratio", "target_chr_fill",
            "auto_min_coverage"}:
        return dict(active=False, status="unused", reason="No partner pruning or guided search")
    if dest in MANUAL_FILTERS:
        if dest == 'min_block' and args.auto_tune_paf:
            explicit = bool(getattr(args, 'asa_min_block_explicit', False))
            return dict(active=explicit, status='explicit_admission_floor' if explicit else 'default_diagnostic_only',
                        reason='Explicit min_block excludes shorter alignments before every ASA method. The optimizer can choose a higher threshold. The manual default is diagnostic only.')
        return dict(active=not args.auto_tune_paf,status='manual_filter' if not args.auto_tune_paf else 'diagnostic_only',reason='Manual cutoff. Automatic filtering does not enforce this value.' if args.auto_tune_paf else 'Manual filter cutoff.')
    if dest in {'auto_min_chr_len_floor','auto_min_chr_len_ratio'}:
        return dict(active=args.min_chr_len==0,status='conditional',reason='Only used when min_chr_len=0')
    if dest == 'guided_local_recovery':
        active = args.auto_tune_paf and args.asa_method == SYNTENY_GUIDED and args.guided_local_recovery != "off"
        return dict(active=active, status='experimental_asa' if active else 'inactive_asa',
                    reason='Optional residual exact-path recovery after guided filtering, before cleanup and drawing')
    if dest in {'asa_method','asa_retention','asa_pair_support'}:
        active = args.auto_tune_paf and (
            dest == 'asa_method' or args.asa_method in (*RETENTION_METHODS, 'score')
            or (dest == 'asa_pair_support' and args.asa_method == 'partner'))
        return dict(active=active,status='experimental_asa' if active else 'inactive_asa',reason='Selects ASA variant; retention applies to score and both constrained methods. Partner support also applies to partner')
    if dest.startswith('optimizer_'):
        return dict(active=args.auto_tune_paf and (args.asa_method in (SYNTENY_GUIDED, 'dedup', 'partner') or (dest=='optimizer_rounds' and args.asa_method in SEARCH_METHODS)),
                    status='advanced_internal', reason='Annealing settings for guided search and related ablations')
    if dest in {'clean_weak_pairs','weak_pair_ratio','min_weak_pair_blocks'}:
        return dict(active=(not args.auto_tune_paf or args.asa_method in SEARCH_METHODS)
                    and (dest == 'clean_weak_pairs' or args.clean_weak_pairs), status='conditional',
                    reason='Optional cleanup in manual and synteny-guided modes')
    if dest in {'max_partners_per_chr','partner_cap_mode'}:
        active = (args.auto_tune_paf and args.asa_method not in RETENTION_METHODS
                  or not args.auto_tune_paf and args.clean_weak_pairs and dest == 'max_partners_per_chr')
        return dict(active=active, status='conditional',
                    reason='Zero disables count-based partner ranking. Constrained methods use this only for initial diagnostics.')
    if dest == 'cap_to_target_blocks':
        return dict(active=args.auto_tune_paf, status='conditional', reason='Drawing targets apply in automatic mode')
    if dest in {'sv_caller', 'sv_caller_file', 'sv_caller_file_format'}:
        return dict(active=bool(args.sv_caller if dest == 'sv_caller' else args.sv_caller_file),
                    status='external_caller', reason='External software execution or result import only')
    if dest in {'block', 'block_limit'}:
        return dict(active=dest=='block' or args.block, status='drawing_cap',
                    reason='Default: up to 10000 per adjacent pair after filtering. --no-block disables only this limit.')
    if dest == 'block_strategy':
        active = args.block or args.max_blocks > 0 or (args.auto_tune_paf and args.cap_to_target_blocks and
                                                       (args.target_blocks_per_pair > 0 or args.target_blocks > 0))
        return dict(active=active, status='drawing_strategy',
                    reason='Used only on overflow. Independent positive --max-blocks and enabled targets still apply with --no-block.')
    if dest == 'max_blocks':
        return dict(active=args.max_blocks>0, status='drawing_cap', reason='Final plot-wide cap. Zero disables it.')
    if dest in {'target_blocks','target_blocks_per_pair'}:
        return dict(active=args.auto_tune_paf and args.cap_to_target_blocks and getattr(args,dest)>0,
                    status='conditional_cap_otherwise_report',reason='Draw cap only when enabled and positive')
    if dest in {'final_noise_filter','final_noise_continuity_gap','final_noise_borderline_ratio'}:
        return dict(active=(not args.auto_tune_paf or args.asa_method not in RETENTION_METHODS)
                    and (dest == 'final_noise_filter' or args.final_noise_filter),
                    status='conditional', reason='Noise scoring or cleanup outside the two constrained methods')
    if dest in DISPLAY:return dict(active=True,status='display',reason='Controls representation, not biological event evidence')
    from .assembly_callers import ASSEMBLY_CALLERS, EXECUTABLES, REQUIREMENTS
    if dest in {name.replace('-', '_') + '_bin' for name in EXECUTABLES}:
        selected = set(args.sv_caller or [])
        key = dest[:-4].replace('_', '-')
        active = any(key in REQUIREMENTS[c] for c in selected & set(ASSEMBLY_CALLERS))
        return dict(active=active,status='external_caller',reason='Dependency used by selected assembly callers only')
    if dest in {'pav_dir','sv_query_hap2','external_sv_min_size','external_sv_max_size'}:
        selected = set(args.sv_caller or [])
        active = ('pav' in selected if dest=='pav_dir' else 'dipcall' in selected if dest=='sv_query_hap2'
                  else bool(selected & {'assemblytics','gsalign'}) if dest=='external_sv_max_size'
                  else bool(selected & set(ASSEMBLY_CALLERS)))
        return dict(active=active,status='external_caller',reason='Caller-specific assembly input or event size setting')
    if dest in {'syri_bin','svim_asm_bin','sv_samtools','sv_alignment_preset','svim_asm_max_size'}:
        selected=set(args.sv_caller or [])
        users=({'syri'} if dest=='syri_bin' else {'svim-asm','mumandco'} if dest=='sv_samtools'
               else {'svim-asm','paftools'} if dest=='sv_alignment_preset' else {'svim-asm'})
        return dict(active=bool(users & selected),status='external_caller',reason='Only used when the corresponding external caller is selected')
    if dest in {'top_genome','bottom_genome','top_label','bottom_label'}:
        return dict(active=not (args.genomes or args.positional_genomes),status='legacy_alias',reason='Two-genome aliases; use --genomes and --genome-labels')
    if dest=='paf':
        return dict(active=bool(args.paf) and not bool(args.pafs),status='legacy_alias',reason='Two-genome alias; use --pafs')
    if dest in {'explain_config','print_effective_config','help_all','write_config_template','version'}:
        return dict(active=bool(getattr(args,dest,None)),status='inspection_or_control',reason='Inspection/control action, not a scientific parameter')
    return dict(active=True,status='conditional_or_active',reason='See full help and effective run stages for context')


def describe(parser,args,base_defaults,config_parameters,argv,optimizer_meta,*,selector_requests=None):
    explicit=explicit_destinations(parser,argv)
    if getattr(args, "positional_genomes", None):
        explicit.add("positional_genomes")
    parameters={}
    for dest,value in vars(args).items():
        if dest=='color_config':continue
        source='command_line' if dest in explicit else 'config.parameters' if dest in config_parameters else 'default'
        if dest.startswith('optimizer_'):
            key={'optimizer_rounds':'rounds','optimizer_start_temp':'start_temperature','optimizer_cooling':'cooling'}[dest]
            source=optimizer_meta[key]['source']
        default={'optimizer_rounds':200,'optimizer_start_temp':5.0,'optimizer_cooling':.97}.get(dest,base_defaults.get(dest))
        parameters[dest]=dict(value=value,requested=value,effective=value,default=default,source=source,**activation(dest,args))
        if args.auto_tune_paf and dest in MANUAL_FILTERS:
            parameters[dest]['effective'] = None
            if dest == 'min_block':
                floor = value if args.asa_min_block_explicit else None
                parameters[dest].update(admission_floor=floor, effective=floor)
    selectors={"filter_method", "asa_method", "auto_tune_paf"}
    source = ("command_line" if explicit & selectors else
              "config.parameters" if selectors & set(config_parameters) else "default")
    for name in selectors.intersection(parameters):
        row = parameters[name]
        row["requested_source"] = row["source"]
        if selector_requests is not None:
            row["requested"] = selector_requests[name] if name in explicit or name in config_parameters else None
        row["source"] = source
        if name == "asa_method" and not args.auto_tune_paf:
            row.update(value=None, effective=None, reason="Manual filtering disables automatic ASA methods")
    return dict(schema='autokys.effective_config.v1',phase='declared_before_input',phases=[dict(name='declared_before_input')],parameters=parameters,
                optimizer=optimizer_meta,
                data_derived_pending=['selected chromosome cutoff/fallback','dominant skeleton and per-pair ASA thresholds','mapping preset selection','automatic margins/height','HTML input chromosome order and display-only flips'],
                browser_layout=dict(status='not_yet_rendered',actual_order_source='SVG metadata autokys-render-trace, window.AUTOKARYOSCOPE_RENDER_TRACE or Export layout trace JSON; not inferred from loaded order'),
                formulas=dict(auto_min_chr_len='max(auto_min_chr_len_floor, longest_sequence_length * auto_min_chr_len_ratio) when min_chr_len=0; retain longest if selection is empty',
                              auto_height='max(height, top_y + row_gap * (number_of_genomes - 1) + max(170, ceil(bar_height / 2) + 158)) before browser annotations',
                              per_pair_threads='max(1, threads // max(1,min(threads,pair_workers,number_of_adjacent_pairs)))'),
                non_dependencies=['External event records are independent of the final drawing caps'],
                warning='Pre-input configuration is not the final data-derived ASA state, evidence of biological normality, or a claim of optimal defaults.')


def record_resolution(report,phase,**values):
    """Keep requested values while exposing actual per-pair and drawing values."""
    report['phase']=phase
    report.setdefault('data_derived',{}).update(values)
    report['phases'].append(dict(name=phase,resolved_fields=list(values)))
    if phase=='resolved_after_analysis':
        report['data_derived_pending']=['automatic margins/height','HTML input chromosome order and display-only flips']
    if 'per_pair_filter_parameters' in values:
        pairs=values['per_pair_filter_parameters']
        for name in MANUAL_FILTERS|{'min_pair_blocks'}:
            if name in report['parameters']:
                report['parameters'][name]['effective']={str(i):p.get(name) for i,p in pairs.items()}
                row=report['parameters'][name]
                row['effective_source']='per_pair_analysis_result'
                if name=='min_block' and 'admission_floor' in row:
                    row['adaptive_threshold']=row['effective']
                    row['effective']={i:max(row['admission_floor'] or 0, n or 0)
                                      for i,n in row['adaptive_threshold'].items()}
                    row['threshold_scope']='Ordinary filtering. Local protection can override adaptive thresholds, never the admission floor.'
    for name in {'height','margin_left'}&values.keys():
        if name in report['parameters']:
            report['parameters'][name]['effective']=values[name]
            report['parameters'][name]['effective_source']='resolved_for_rendering'
    if phase=='resolved_after_rendering':report['data_derived_pending']=[]


def explanation(report):
    lines=['AutoKaryoScope configuration (before input processing)',
           'source: default | config.parameters | command_line | advanced | derived',
           'Data-derived thresholds are reported after an actual analysis, not guessed here.','']
    for key,row in report['parameters'].items():
        lines.append(f"{key} = {json.dumps(row['value'])} [{row['source']}; {row['status']}; active={row['active']}]")
        if key in MANUAL_FILTERS or key in {'block', 'block_limit', 'block_strategy', 'max_blocks', 'asa_method'}:
            lines.append('  ' + row['reason'])
    lines+=['','Optimizer schedule: '+json.dumps(report['optimizer'],sort_keys=True),
            'Independent controls: '+ '; '.join(report['non_dependencies'])]
    return '\n'.join(lines)+'\n'


def write_json(path,report, *, exclusive=False):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    with path.open("x" if exclusive else "w", encoding="utf-8") as out:
        out.write(json.dumps(report,indent=2,default=str)+'\n')
