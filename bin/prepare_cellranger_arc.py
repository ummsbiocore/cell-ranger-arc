#!/usr/bin/env python3

import os, argparse
from collections import defaultdict

def main(args):

	groups = read_configuration(args.configuration, args.mate)

	for group in groups:
		process_group(group, groups, args.mate)

def process_group(group, groups, mate):

	os.makedirs(group, exist_ok=True)
	os.makedirs('%s/RNA' % (group), exist_ok=True)
	os.makedirs('%s/ATAC' % (group), exist_ok=True)

	os.rename(groups[group][('RNA', 'R1')], "%s/RNA/%s_S1_L001_R1_001.fastq.gz" % (group, group))
	os.rename(groups[group][('RNA', 'R2')], "%s/RNA/%s_S1_L001_R2_001.fastq.gz" % (group, group))
	os.rename(groups[group][('ATAC', 'R1')], "%s/ATAC/%s_S1_L001_R1_001.fastq.gz" % (group, group))
	os.rename(groups[group][('ATAC', 'R2')], "%s/ATAC/%s_S1_L001_R2_001.fastq.gz" % (group, group))

	if args.mate == 'triple':
		os.rename(groups[group][('RNA', 'R3')], "%s/RNA/%s_S1_L001_I2_001.fastq.gz" % (group, group))
		os.rename(groups[group][('ATAC', 'R3')], "%s/ATAC/%s_S1_L001_I2_001.fastq.gz" % (group, group))

def read_configuration(configuration_infile, mate):
	groups = defaultdict(dict)
	with open(configuration_infile) as infile:
		header = infile.readline().rstrip().split('\t')
		for line in infile:
			cur = line.rstrip().split('\t')
			
			if cur[2] == 'Gene Expression':
			    assay = 'RNA'
			else:
			    assay = 'ATAC'
			    
			groups[cur[1]][(assay, 'R1')] = '%s.R1.fastq.gz' % cur[0]
			groups[cur[1]][(assay, 'R2')] = '%s.R2.fastq.gz' % cur[0]

			if mate == 'triple':
				groups[cur[1]][(assay, 'R3')] = '%s.R3.fastq.gz' % cur[0]
				
	return groups

def parseArguments():
	parser = argparse.ArgumentParser(prog="prepare_cellranger_arc", description='', usage='%(prog)s [options]')
	input_args = parser.add_argument_group('Input')
	input_args.add_argument('-c', '--configuration', required=True, help='Configuration file.', metavar='', dest='configuration')
	input_args.add_argument('-m', '--mate', required=True, help='Mate.', metavar='', dest='mate')
	return parser.parse_args()

if __name__ == "__main__":
	args = parseArguments()
	main(args)