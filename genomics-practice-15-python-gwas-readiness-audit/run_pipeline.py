#!/usr/bin/env python3
"""Content-addressed, resumable audit workflow with an actual read-only plan."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import platform

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy

from audit import (INPUT_NAME, digest, load_source, audit_table, metadata_readiness,
                   write_gzip_csv)

ROOT = Path(__file__).resolve().parent


def signature():
    files = ['data/'+INPUT_NAME,'config/audit.json','data/study_metadata.json',
             'data/source_manifest.json','requirements.txt','run_pipeline.py','audit.py']
    values = {name:digest(ROOT/name) for name in files}
    values['environment'] = {'python':platform.python_version(),'numpy':np.__version__,
                            'pandas':pd.__version__,'scipy':scipy.__version__,
                            'matplotlib':matplotlib.__version__}
    return hashlib.sha256(json.dumps(values,sort_keys=True).encode()).hexdigest(),values


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=ROOT/'outputs')
    parser.add_argument('--dry-run',action='store_true')
    parser.add_argument('--force',action='store_true')
    args = parser.parse_args()
    key,inputs = signature()
    config = json.loads((ROOT/'config/audit.json').read_text())
    source = load_source(ROOT/'data'/INPUT_NAME)
    metadata = json.loads((ROOT/'data/study_metadata.json').read_text())
    if args.dry_run:
        print(json.dumps({'status':'validated_read_only_plan','rows':len(source),
                          'stages':['identity','numerical_audit','metadata_gate','report','output_hashes'],
                          'signature':key},indent=2))
        return
    output = args.output.resolve()
    state_path = output/'workflow_state.json'
    if state_path.exists() and not args.force:
        state = json.loads(state_path.read_text())
        if state['signature'] == key and all((output/name).is_file() and digest(output/name)==value
                                             for name,value in state['outputs'].items()):
            print('Verified cached outputs; no stages rerun.')
            return
    output.mkdir(parents=True,exist_ok=True)
    state_path.unlink(missing_ok=True) # An incomplete rerun must not retain a success receipt.
    result = audit_table(source,config)
    write_gzip_csv(result,output/'variant_audit.csv.gz')
    flags = Counter()
    for column in ['fatal_reasons','review_reasons']:
        for value in result[column]:
            flags.update(value.split(';') if value else [])
    pd.DataFrame(sorted(flags.items()),columns=['reason','rows']).to_csv(output/'flag_counts.csv',index=False)
    metadata_table = metadata_readiness(metadata)
    metadata_table.to_csv(output/'metadata_readiness.csv',index=False)
    valid = result[result.numerically_valid]
    pd.DataFrame([{'metric':name,'value':value} for name,value in {
        'audited_rows':len(result),'numerically_valid':int(result.numerically_valid.sum()),
        'fatal_rows':int((~result.numerically_valid).sum()),
        'rows_with_review_flags':int(result.has_review_flag.sum()),
        'source_p_below_5e8':int((valid.source_neglog10p > -np.log10(5e-8)).sum()),
        'minimum_variant_n':float(valid.sample_size.min()),'maximum_variant_n':float(valid.sample_size.max()),
        'point_wald_gap_above_tolerance':int(((valid.source_neglog10p-valid.wald_neglog10p).abs()>config['wald_log10_tolerance']).sum()),
        'metadata_fields_requiring_review':int(metadata_table.status.ne('verified').sum())
    }.items()]).to_csv(output/'audit_summary.csv',index=False)
    thresholds = []
    for threshold in [.05,.1,.25,.5]:
        thresholds.append({'rounding_gap_threshold':threshold,
                           'review_rows':int((valid.rounding_gap_log10>threshold).sum())})
    pd.DataFrame(thresholds).to_csv(output/'threshold_sensitivity.csv',index=False)
    pd.DataFrame([{'minimum_n_threshold':threshold,
                   'rows_below_threshold':int((valid.sample_size<threshold).sum())}
                  for threshold in [100000,150000,200000,250000]]).to_csv(output/'coverage_sensitivity.csv',index=False)
    source.iloc[(valid.sort_values('source_neglog10p',ascending=False).head(20).source_row-1).to_numpy()].to_csv(output/'source_top20_rows.tsv',sep='\t',index=False)
    # A plot is an audit diagnostic, not a genome-wide discovery/QQ analysis.
    fig,axes = plt.subplots(2,2,figsize=(11,8),constrained_layout=True)
    axes[0,0].hist(valid.sample_size,bins=40,color='#147D92')
    axes[0,0].set(title='Per-variant sample size',xlabel='Source N',ylabel='Variants')
    subset = valid.iloc[::max(1,len(valid)//15000)]
    axes[0,1].scatter(subset.wald_neglog10p,subset.source_neglog10p,s=3,alpha=.3,color='#147D92')
    maximum = max(subset.wald_neglog10p.max(),subset.source_neglog10p.max())
    axes[0,1].plot([0,maximum],[0,maximum],ls='--',color='gray')
    axes[0,1].set(title='Source p versus unadjusted Wald approximation',xlabel='Wald -log10(p)',ylabel='Source -log10(p)')
    axes[1,0].hist(valid.hapmap_reference_frequency.dropna(),bins=40,color='#147D92')
    axes[1,0].set(title='HapMap CEU reference frequency',xlabel='Source reference frequency (not study EAF)',ylabel='Variants')
    axes[1,1].barh([x.replace('_',' ') for x in sorted(flags)], [flags[x] for x in sorted(flags)],color='#CC8727')
    axes[1,1].set(title='Nonexclusive review/failure flags',xlabel='Rows')
    fig.savefig(output/'gwas_audit.png',dpi=170)
    fig.savefig(output/'gwas_audit.svg',metadata={'Date':None})
    # Normalize SVG whitespace before recording output hashes.
    svg_path = output / 'gwas_audit.svg'
    svg_text = svg_path.read_text(encoding='utf-8')
    svg_path.write_text(
        '\n'.join(line.rstrip() for line in svg_text.splitlines()).rstrip('\n') + '\n',
        encoding='utf-8',
    )
    plt.close(fig)
    summary = {'status':'validated','scope':'first 100000 unchanged source data rows',
               'numerical_rows':len(valid),'fatal_rows':len(result)-len(valid),
               'flags':dict(sorted(flags.items())),
               'harmonization_readiness':'blocked: coordinates and study EAF unavailable; palindromes unresolved',
               'wald_comparison':'review only: rounding and uncertain GC correspondence',
               'not_executed':['association fitting','reference allele alignment','LD clumping','PRS','MR','fine-mapping']}
    (output/'audit_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    report = ['# Stakeholder audit report','',
              f'Validated {len(result):,} original GIANT BMI rows; {len(valid):,} passed the numerical rules.',
              f'Nonexclusive flag counts: {dict(sorted(flags.items()))}.','',
              'Decision: retain original statistics for inspection; hold automated cross-study harmonization.',
              'The frequency column is external HapMap CEU frequency. Chromosome and position are absent.',
              'A p-versus-Wald discrepancy is a review signal, not evidence of a defective association result.',
              'The input is a source-order engineering subset, not a representative genome scan or independent replication.',
              'Next requirements: verified build-matched coordinates, defensible allele alignment, study EAF when needed, and a compatible LD resource.']
    (output/'stakeholder_report.md').write_text('\n'.join(report)+'\n')
    # Success is recorded last and includes every scientific output hash.
    artifacts = {p.name:digest(p) for p in sorted(output.iterdir()) if p.is_file() and p.name!='workflow_state.json'}
    state_path.write_text(json.dumps({'status':'validated','signature':key,'inputs':inputs,'outputs':artifacts},indent=2,sort_keys=True)+'\n')
    print(json.dumps(summary,indent=2))


if __name__ == '__main__':
    main()
