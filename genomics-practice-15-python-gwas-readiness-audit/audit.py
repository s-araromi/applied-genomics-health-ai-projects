"""GWAS summary-statistic audit preserving source semantics and precision.

This project does not fit association models or assert GWAS-SSF compliance.
The HapMap frequency is retained as reference frequency, never renamed EAF.
"""
from decimal import Decimal, InvalidOperation
import gzip
import hashlib
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

HEADERS = ['SNP', 'A1', 'A2', 'Freq1.Hapmap', 'b', 'se', 'p', 'N']
INPUT_HASH = '6f9d755fd3be32c745e465b4596b4c1d0a726ebfa2a524f6dd8fe94b2e7ec47c'
INPUT_NAME = 'giant_bmi_first100000.tsv.gz'


def digest(path):
    result = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for block in iter(lambda: handle.read(1024*1024), b''):
            result.update(block)
    return result.hexdigest()


def load_source(path):
    if digest(path) != INPUT_HASH:
        raise ValueError('Pinned subset identity mismatch')
    data = pd.read_csv(path, sep='\t', dtype=str, keep_default_na=False)
    if list(data) != HEADERS or len(data) != 100000:
        raise ValueError('Unexpected source dimensions or schema')
    return data


def decimal_value(token):
    try:
        value = Decimal(str(token))
    except InvalidOperation as exc:
        raise ValueError('Not a decimal number') from exc
    if not value.is_finite():
        raise ValueError('Nonfinite number')
    return value


def rounding_interval(token):
    """Half a final displayed digit; an explicit sensitivity model, not certainty."""
    value = decimal_value(token)
    half_unit = Decimal(5).scaleb(value.as_tuple().exponent - 1)
    return float(value - half_unit), float(value + half_unit)


def neglogp(token):
    value = decimal_value(token)
    if not Decimal(0) < value <= Decimal(1):
        raise ValueError('P value outside (0,1]')
    return float(-value.log10())


def wald_neglogp(z):
    return -(math.log(2) + norm.logsf(abs(z))) / math.log(10)


def audit_row(row, config):
    fatal = []
    review = []
    result = {'variant_id': row['SNP'], 'effect_allele': row['A1'], 'other_allele': row['A2']}
    if not row['SNP']:
        fatal.append('missing_variant_id')
    alleles = (row['A1'], row['A2'])
    if any(a not in {'A','C','G','T'} for a in alleles) or alleles[0] == alleles[1]:
        fatal.append('invalid_snp_alleles')
    if frozenset(alleles) in {frozenset('AT'), frozenset('CG')}:
        review.append('palindromic_unresolved')
    try:
        beta = float(decimal_value(row['b']))
        se = float(decimal_value(row['se']))
        n = decimal_value(row['N'])
        lp = neglogp(row['p'])
        if not all(math.isfinite(x) for x in (beta,se,float(n),lp)) or se <= 0 or n <= 0:
            raise ValueError('Invalid numerical range')
        if n != n.to_integral_value():
            review.append('fractional_n_semantics')
        if row['Freq1.Hapmap'] in {'NA','na','nan',''}:
            freq = None
            review.append('missing_reference_frequency')
        else:
            freq = float(decimal_value(row['Freq1.Hapmap']))
            if not math.isfinite(freq) or not 0 <= freq <= 1:
                raise ValueError('Invalid reference frequency')
        point_wald = wald_neglogp(beta/se)
        blo,bhi = rounding_interval(row['b'])
        slo,shi = rounding_interval(row['se'])
        min_abs_beta = 0 if blo <= 0 <= bhi else min(abs(blo),abs(bhi))
        max_abs_beta = max(abs(blo),abs(bhi))
        min_wald = wald_neglogp(min_abs_beta/shi)
        max_wald = wald_neglogp(max_abs_beta/slo) if slo > 0 else math.inf
        # P-value display precision is allowed too; never alter the source p.
        p_decimal = decimal_value(row['p'])
        half = Decimal(5).scaleb(p_decimal.as_tuple().exponent - 1)
        plo, phi = p_decimal-half, min(Decimal(1),p_decimal+half)
        p_lp_low = float(-phi.log10())
        p_lp_high = float(-plo.log10()) if plo > 0 else math.inf
        discrepancy = max(0., min_wald - p_lp_high, p_lp_low - max_wald)
        if discrepancy > config['wald_log10_tolerance']:
            review.append('wald_relation_review')
        if n < config['minimum_variant_n']:
            review.append('low_sample_size')
        result.update(beta=beta, standard_error=se, sample_size=float(n),
                      hapmap_reference_frequency=freq, source_neglog10p=lp,
                      wald_neglog10p=point_wald, rounding_gap_log10=discrepancy)
    except (ValueError, OverflowError):
        fatal.append('invalid_numerical_field')
        for field in ['beta','standard_error','sample_size','hapmap_reference_frequency',
                      'source_neglog10p','wald_neglog10p','rounding_gap_log10']:
            result[field] = None
    result['fatal_reasons'] = ';'.join(fatal)
    result['review_reasons'] = ';'.join(review)
    return result


def audit_table(source, config):
    if list(source) != HEADERS:
        raise ValueError('Unrecognized column schema')
    rows = [audit_row(row,config) for row in source.to_dict('records')]
    result = pd.DataFrame(rows)
    result.insert(0,'source_row',np.arange(1,len(result)+1))
    duplicated = source.duplicated(['SNP','A1','A2'],keep=False).to_numpy()
    for index in np.flatnonzero(duplicated):
        existing = result.loc[index,'fatal_reasons']
        result.loc[index,'fatal_reasons'] = existing + (';' if existing else '') + 'duplicate_allele_key'
    result['numerically_valid'] = result.fatal_reasons.eq('')
    result['has_review_flag'] = result.review_reasons.ne('')
    return result


def metadata_readiness(metadata):
    rows = []
    for field in ['trait','release','ancestry_description','assembly','effect_allele_definition',
                  'effect_unit','pvalue_gc_status','coordinates','study_effect_allele_frequency',
                  'imputation_quality','per_variant_sample_size']:
        item = metadata[field]
        rows.append({'field':field,'status':item['status'],'value':item['value'],
                     'evidence':item['evidence']})
    return pd.DataFrame(rows)


def write_gzip_csv(frame,path):
    with Path(path).open('wb') as raw:
        with gzip.GzipFile(filename='',fileobj=raw,mode='wb',mtime=0) as compressed:
            compressed.write(frame.to_csv(index=False,float_format='%.12g').encode())
