"""One UV integration and one trace per MS run; never match BF experiment names."""
from __future__ import annotations
import re
import pandas as pd


def normalized_name(s):
    s=str(s).replace('\\','/').rsplit('/',1)[-1].strip().casefold()
    return re.sub(r'\.raw$','',s)


def run_key(experiment, raw_file):
    return (str(experiment),str(raw_file))


def candidates(sample, runs, injection_number=None):
    target=normalized_name(sample)
    exact=[r for r in runs if normalized_name(r[1])==target]
    numbered=[r for r in runs if re.fullmatch(re.escape(target)+r'_\d+',normalized_name(r[1]))]
    if injection_number is not None:
        matched=[r for r in numbered if int(normalized_name(r[1]).rsplit('_',1)[1])==injection_number]
        if matched: return matched
        # A conflicting explicit suffix is never silently ignored. An exact
        # unsuffixed RAW is still a valid name match, but number is unverified.
        return exact
    return exact or numbered


def match_uv(runs, integrations, traces, overrides=None):
    """Returns a per-run inventory plus unmatched UV rows, with conflicts unassigned.
    Overrides map source IDs to exact (experiment, raw_file) tuples or None.
    """
    runs=list(dict.fromkeys(runs)); overrides=overrides or {}; rows=[]; assignments={}; pending=[]
    for kind,items in [('integration',integrations),('trace',traces)]:
        for item in items:
            number=None
            if kind=='trace':
                value=str(item.metadata.get('injection information',{}).get('Number','')).strip()
                if re.fullmatch(r'\d+',value): number=int(value)
            name_choices=candidates(item.sample_name,runs)
            choices=candidates(item.sample_name,runs,number)
            if item.source_id in overrides:
                selected=overrides[item.source_id]
                choices=[selected] if selected in runs else []
                reason='Manual match' if choices else 'Manually unassigned'
            else:
                if len(choices)==1:
                    reason='Automatic name + injection number' if number is not None and normalized_name(choices[0][1])!=normalized_name(item.sample_name) else 'Automatic name match'
                elif choices: reason='Ambiguous MS RAW'
                elif name_choices and number is not None: reason='Injection number mismatch'
                else: reason='Missing MS' 
            if len(choices)==1:
                assignments.setdefault((choices[0],kind),[]).append((item,reason))
            else: pending.append((kind,item,reason,choices or name_choices))
    for run in runs:
        row={'experiment':run[0],'raw_file':run[1],'ms_status':'Available','integration_file':'','trace_file':'',
             'integration_id':'','trace_id':'','integration_sample':'','trace_sample':'','integration_status':'Missing','trace_status':'Missing','alignment_status':'Not calculated'}
        for kind in ['integration','trace']:
            found=assignments.get((run,kind),[])
            if len(found)==1:
                item,reason=found[0]; row[kind+'_file']=item.source_file; row[kind+'_id']=item.source_id; row[kind+'_sample']=item.sample_name; row[kind+'_status']=reason
            elif found:
                row[kind+'_status']='Conflict: multiple UV files'
                pending.extend((kind,item,'Conflict: multiple UV files',[run]) for item,_ in found)
        if row['integration_id'] and row['trace_id']:
            a=next(x for x in integrations if x.source_id==row['integration_id']); b=next(x for x in traces if x.source_id==row['trace_id'])
            if (a.channel and b.channel and a.channel.casefold()!=b.channel.casefold()) or (a.wavelength_nm is not None and b.wavelength_nm is not None and a.wavelength_nm!=b.wavelength_nm):
                row['alignment_status']='Channel/wavelength mismatch'
            elif normalized_name(a.sample_name)!=normalized_name(b.sample_name):
                row['alignment_status']='Injection names differ: verify manually'
        rows.append(row)
    for kind,item,reason,choices in pending:
        row={'experiment':'','raw_file':'','ms_status':reason,'integration_file':'','trace_file':'',
             'integration_id':'','trace_id':'','integration_sample':'','trace_sample':'','integration_status':'Missing','trace_status':'Missing','alignment_status':'Not calculated',
             'uv_sample_name':item.sample_name,'ms_candidates':'; '.join(f'{a} / {b}' for a,b in choices)}
        row[kind+'_file']=item.source_file; row[kind+'_id']=item.source_id; row[kind+'_sample']=item.sample_name; row[kind+'_status']=reason; rows.append(row)
    return pd.DataFrame(rows,columns=['experiment','raw_file','ms_status','integration_file','trace_file','integration_sample','trace_sample','integration_status','trace_status','alignment_status','uv_sample_name','ms_candidates','integration_id','trace_id']).fillna('')
