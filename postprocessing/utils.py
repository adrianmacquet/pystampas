#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Feb 15 12:59:00 2022

@author: amacquet
"""
import pprint
from pystampas.params import read_yaml

def check_dag_metrics(dag_file):
    
    dag_metrics = dag_file + '.metrics'
    
    try:
        metrics = read_yaml(dag_metrics)
    except Exception as e:
        print(e)
        print('Could not read DAG metrics file. Continue to next step.')
        return {}
    else:
        print('Dag metrics:\n')
        pp = pprint.PrettyPrinter(depth=4)
        pp.pprint(metrics)
        if metrics['jobs_failed'] > 0 or metrics['jobs'] != metrics['jobs_succeeded']:
            print('Some jobs failed. The output of the dag is incomplete. You should \
        consult the logs and re-run the rescue dag before going further.')
        else:
            print('DAG finished correctly.')

        return metrics

def get_analysis_params(p):
    
    result = {}
    
    result['GPS time start'] = p['START']
    result['GPS time end'] = p['END']
    result['Detectors'] = p['IFOS']
    result['Run'] = p['RUN']

    return result