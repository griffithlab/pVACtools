from abc import ABCMeta, abstractmethod
import os
import csv
import sys
import inspect
import requests
import re
import pandas as pd
import time
from subprocess import run, DEVNULL, STDOUT, CalledProcessError
import tempfile
from collections import defaultdict
from Bio import SeqIO
import random
import uuid
import io
from datetime import datetime

import pvactools.lib.run_utils

class IEDB(metaclass=ABCMeta):
    @classmethod
    def iedb_prediction_methods(cls):
        return [prediction_class().iedb_prediction_method for prediction_class in cls.prediction_classes()]

    @abstractmethod
    def parse_iedb_allele_file(self):
        pass

    @abstractmethod
    def iedb_executable_params(self, args):
        pass

    @property
    @abstractmethod
    def iedb_prediction_method(self):
        pass

    @property
    @abstractmethod
    def url(self):
        pass

    @classmethod
    def filter_response(cls, response_text):
        lines = response_text.splitlines()
        remaining_lines = lines.copy()
        for line in lines:
            if line.startswith("allele"):
                return "\n".join(remaining_lines)
            else:
                remaining_lines.pop(0)

    def check_length_valid_for_allele(self, length, allele):
        return True

    def check_iedb_api_response_matches(self, input_file, response_text, epitope_length):
        input_peptides = set()
        with open(input_file) as input_fh:
            for record in SeqIO.parse(input_fh, "fasta"):
                seq = record.seq
                input_peptides.update([seq[i:i+epitope_length] for i in range(0, len(seq)-epitope_length+1)])

        output_peptides = set()
        for record in csv.DictReader(io.StringIO(response_text), delimiter="\t"):
            if 'peptide' in record:
                output_peptides.add(record['peptide'])

        return (input_peptides == output_peptides, input_peptides, output_peptides)


    def predict(self, input_file, allele, epitope_length, iedb_executable_path, iedb_retries, tmp_dir=None, log_dir=None):
        if log_dir is not None:
            log_file = os.path.join(log_dir, "iedb.log")
        else:
            log_file = None
        if iedb_executable_path is not None:
            arguments = [sys.executable]
            arguments.extend(self.iedb_executable_params(iedb_executable_path, self.iedb_prediction_method, allele, input_file, epitope_length))
            try:
                response = run(arguments, check=True, capture_output=True, text=True)
            except CalledProcessError as e:
                print("Command failed with exit code:", e.returncode)
                print("STDERR:", e.stderr)
                raise Exception("An error occurred while calling IEDB:\n{}".format(e.stderr))
            response_text = self.filter_response(response.stdout)

            retries = 0
            while not response_text and retries < iedb_retries:
                print("IEDB response is empty after filtering. Retrying.")
                try:
                    response = run(arguments, check=True, capture_output=True, text=True)
                except CalledProcessError as e:
                    print("Command failed with exit code:", e.returncode)
                    print("STDERR:", e.stderr)
                    raise Exception("An error occurred while calling IEDB:\n{}".format(e.stderr))
                response_text = self.filter_response(response.stdout)
                retries += 1
                print("IEDB: Retry %s of %s" % (retries, iedb_retries))

            if not response_text:
                raise Exception(f"IEDB response is empty after filtering and retrying didn't work. Full stdout before filtering:\n{response.stdout}")

            return (response_text, 'w')
        else:
            with open(input_file, 'r') as input_fh:
                sequence_text = input_fh.read()
                data = {
                    'sequence_text': sequence_text,
                    'method':        self.iedb_prediction_method,
                    'allele':        allele.replace('-DPB', '/DPB').replace('-DQB', '/DQB'),
                    'length':        epitope_length,
                    'user_tool':     'pVac-seq',
                }

            response_timestamp = datetime.now()
            response = requests.post(self.url, data=data)
            (peptides_match, input_peptides, output_peptides) = self.check_iedb_api_response_matches(input_file, response.text, epitope_length)
            retries = 0
            while (response.status_code == 500 or response.status_code == 403 or not peptides_match) and retries < iedb_retries:
                if response.status_code == 200 and not peptides_match:
                    log_text = "IEDB API Output doesn't match input. Retrying.\n"
                    log_text += "{}\n".format(response_timestamp)
                    log_text += "Inputs:\n"
                    log_text += "{}\n".format(data)
                    log_text += "Output:\n"
                    log_text += "{}\n".format(response.text)
                    if log_file:
                        with open(log_file, "a") as log_fh:
                            log_fh.write(log_text)
                    else:
                        print(log_text)

                random.seed(uuid.uuid4().int)
                time.sleep(random.randint(30,90) * retries)
                retries += 1
                print("IEDB: Retry %s of %s" % (retries, iedb_retries))
                response_timestamp = datetime.now()
                response = requests.post(self.url, data=data)
                (peptides_match, input_peptides, output_peptides) = self.check_iedb_api_response_matches(input_file, response.text, epitope_length)

            if response.status_code != 200:
                sys.exit("Error posting request to IEDB.\n%s" % response.text)
            if not peptides_match:
                log_text = "Error. IEDB API Output doesn't match input and number of retries exceeded."
                log_text += "{}\n".format(response_timestamp)
                log_text += "Inputs:\n"
                log_text += "{}\n".format(data)
                log_text += "Output:\n"
                log_text += "{}\n".format(response.text)
                if log_file:
                    with open(log_file, "a") as log_fh:
                        log_fh.write(log_text)
                else:
                    print(log_text)
                sys.exit("Error. IEDB API Output doesn't match input and number of retries exceeded.")

            output_mode = 'w'
            return (response.text, 'w')

class MHCnuggets(metaclass=ABCMeta):
    def check_length_valid_for_allele(self, length, allele):
        return True

    def valid_allele_names_for_class(self, class_type):
        base_dir          = os.path.abspath(os.path.join(os.path.dirname(os.path.realpath(__file__)), '..'))
        alleles_dir       = os.path.join(base_dir, 'supporting_files', 'alleles', class_type)
        alleles_file_name = os.path.join(alleles_dir, "MHCnuggets.txt")
        with open(alleles_file_name, 'r') as fh:
            return list(filter(None, fh.read().split('\n')))

    def predict(self, input_file, allele, epitope_length, iedb_executable_path, iedb_retries, class_type, tmp_dir=None, log_dir=None):
        tmp_output_file = tempfile.NamedTemporaryFile('r', dir=tmp_dir, delete=False)
        script = os.path.join(os.path.dirname(os.path.realpath(__file__)), "call_mhcnuggets.py")
        arguments = ["python", script, input_file, allele, str(epitope_length), class_type, tmp_output_file.name]
        if tmp_dir:
            arguments.extend(['--tmp-dir', tmp_dir])
        stderr_fh = tempfile.NamedTemporaryFile('w', dir=tmp_dir, delete=False)
        try:
            response = run(arguments, check=True, stdout=DEVNULL, stderr=stderr_fh)
        except:
            stderr_fh.close()
            with open(stderr_fh.name, 'r') as fh:
                err = fh.read()
            os.unlink(stderr_fh.name)
            raise Exception("An error occurred while calling MHCnuggets:\n{}".format(err))
        stderr_fh.close()
        os.unlink(stderr_fh.name)
        tmp_output_file.close()
        df = pd.read_csv(tmp_output_file.name)
        os.unlink(tmp_output_file.name)
        return (df, 'pandas')

class PredictionClass(metaclass=ABCMeta):
    valid_allele_names_dict = {}
    allele_cutoff_dict = {}

    @classmethod
    def prediction_classes(cls):
        prediction_classes = []
        if not inspect.isabstract(cls):
            prediction_classes.append(cls)
        for subclass in cls.__subclasses__():
            prediction_classes.extend(subclass.prediction_classes())
        return prediction_classes

    @classmethod
    def prediction_methods(cls):
        return sorted([prediction_class.__name__ for prediction_class in cls.prediction_classes()])

    @classmethod
    def prediction_methods_with_all(cls):
        methods = cls.prediction_methods()
        methods.extend(['all', 'all_class_i', 'all_class_ii'])
        return methods

    @classmethod
    def prediction_class_for_iedb_prediction_method(cls, method):
        prediction_classes = cls.prediction_classes()
        for prediction_class in prediction_classes:
            prediction_class_object = prediction_class()
            if ( issubclass(prediction_class_object.__class__, IEDBMHCI) or issubclass(prediction_class_object.__class__, IEDBMHCII) ) and prediction_class_object.iedb_prediction_method == method:
                return prediction_class_object
        module = getattr(sys.modules[__name__], method)
        return module()

    @classmethod
    def prediction_class_name_for_iedb_prediction_method(cls, method):
        return cls.prediction_class_for_iedb_prediction_method(method).__class__.__name__

    @classmethod
    def allele_info(cls, prediction_algorithms, name_filter):
        alleles = defaultdict(list)
        if prediction_algorithms is None:
            prediction_classes = cls.prediction_classes()
        else:
            prediction_classes = map(lambda a: globals()[a], prediction_algorithms.split(','))
        for prediction_class in prediction_classes:
            for allele in prediction_class().valid_allele_names():
                if name_filter is not None:
                    if name_filter.lower() in allele.lower():
                        alleles[allele].append(prediction_class.__name__)
                else:
                    alleles[allele].append(prediction_class.__name__)
        info = []
        for allele, prediction_algorithms in alleles.items():
            info.append({
                'name': allele,
                'prediction_algorithms': prediction_algorithms,
            })
        return info

    @classmethod
    def all_valid_allele_names(cls):
        valid_alleles = set()
        for prediction_class in cls.prediction_classes():
            valid_alleles.update(prediction_class().valid_allele_names())
        return list(valid_alleles)

    @classmethod
    def check_alleles_valid(cls, alleles):
        valid_alleles = cls.all_valid_allele_names()
        for allele in alleles:
            if allele not in valid_alleles:
                sys.exit("Allele %s not valid. Run `pvactools valid_alleles` for a list of valid allele names." % allele)

    @classmethod
    def allele_to_species_map(self):
        return {
            'HLA' : 'human',
            'DP'  : 'human',
            'DQ'  : 'human',
            'DR'  : 'human',
            'Aotr': 'three-striped night monkey',
            'Atbe': 'white-fronted spider monkey',
            'Atfu': 'black-headed spider monkey',
            'Bogr': 'domestic yak',
            'BoLA': 'cow',
            'Caja': 'common marmoset',
            'Ceat': 'sooty mangabey',
            'Cemi': 'blue monkey',
            'Chae': 'grivet',
            'Chsa': 'green monkey',
            'Chpy': 'vervet monkey',
            'DLA' : 'dog',
            'Eqca': 'horse',
            'Gaga': 'chicken',
            'Gobe': 'eastern gorilla',
            'Gogo': 'gorilla',
            'H-2' : 'mouse',
            'H2'  : 'mouse',
            'Hyla': 'lar gibbon',
            'Lero': 'golden lion tamarin',
            'Maar': 'stump-tailed macaque',
            'Maas': 'assam macaque',
            'Mafa': 'crab-eating macaque',
            'Malo': 'northern pig-tailed macaque',
            'Mamu': 'rhesus macaque',
            'Mane': 'southern pig-tailed macaque',
            'Math': 'tibetan macaque',
            'Onmy': 'rainbow trout',
            'Ovar': 'sheep',
            'Paan': 'olive baboon',
            'Pacy': 'yellow baboon',
            'Paha': 'hamadryas baboon',
            'Papa': 'bonobo',
            'Patr': 'chimpanzee',
            'Pipi': 'white-faced saki',
            'Poab': 'sumatran orangutan',
            'Popy': 'bornean orangutan',
            'Rano': 'norway rat',
            'Safu': 'brown-mantled tamarin',
            'Sage': "Geoffroy's tamarin",
            'Sala': 'white-lipped tamarin',
            'Samy': 'moustached tamarin',
            'Saoe': 'cottontop tamarin',
            'Sasa': 'atlantic salmon',
            'Sasc': 'common squirrel monkey',
            'SLA' : 'pig',
        }

    @classmethod
    def species_for_allele(self, allele):
        species = [v for k,v in PredictionClass.allele_to_species_map().items() if allele.startswith(k)]
        if len(species) == 1:
            return species[0]
        elif len(species) == 0:
            raise Exception("Unable to determine species for allele {}".format(allele))
        else:
            raise Exception("Multiple matching species found for allele {}".format(allele))

    @classmethod
    def parse_allele_cutoff_file(cls):
        base_dir                = os.path.abspath(os.path.join(os.path.dirname(os.path.realpath(__file__)), '..'))
        alleles_dir             = os.path.join(base_dir, 'supporting_files', 'alleles')
        allele_cutoff_file_name = os.path.join(alleles_dir, "cutoffs.csv")
        cutoffs = {}
        with open(allele_cutoff_file_name) as allele_cutoff_file:
            csv_reader = csv.DictReader(allele_cutoff_file)
            for row in csv_reader:
                cutoffs[row['allele']] = row['allele_specific_cutoff']
        return cutoffs

    @classmethod
    def print_all_allele_cutoffs(cls):
        if not cls.allele_cutoff_dict:
            cls.allele_cutoff_dict = cls.parse_allele_cutoff_file()
        for allele, cutoff in sorted(cls.allele_cutoff_dict.items()):
            print("%s\t%s" % (allele, cutoff))

    @classmethod
    def cutoff_for_allele(cls, allele):
        if not cls.allele_cutoff_dict:
            cls.allele_cutoff_dict = cls.parse_allele_cutoff_file()
        return cls.allele_cutoff_dict.get(allele, None)

    @abstractmethod
    def valid_allele_names(self):
        pass

    @property
    @abstractmethod
    def needs_epitope_length(self):
        pass

    def check_allele_valid(self, allele):
        valid_alleles = self.valid_allele_names()
        if allele not in valid_alleles:
            sys.exit("Allele %s not valid for method %s. Run `pvactools valid_alleles -p %s` for a list of valid allele names." % (allele, self.__class__.__name__, self.__class__.__name__))


class MHCI(PredictionClass, metaclass=ABCMeta):
    @property
    def needs_epitope_length(self):
        return True

class DeepImmuno(MHCI):
    def valid_allele_names(self):
        base_dir          = os.path.abspath(os.path.join(os.path.dirname(os.path.realpath(__file__)), '..'))
        alleles_dir       = os.path.join(base_dir, 'supporting_files', 'alleles', 'class_i')
        alleles_file_name = os.path.join(alleles_dir, "DeepImmuno.tsv")
        alleles           = []
        with open(alleles_file_name) as alleles_file:
            tsv_reader = csv.DictReader(alleles_file, delimiter='\t')
            for row in tsv_reader:
                alleles.append(row['HLA'])
        return alleles

    def check_length_valid_for_allele(self, length, allele):
        return True

    def valid_lengths_for_allele(self, allele):
        return [9,10]

    def predict(self, input_file, allele, epitope_length, iedb_executable_path, iedb_retries, tmp_dir=None, log_dir=None):
        results = pd.DataFrame()
        all_epitopes = []
        for record in SeqIO.parse(input_file, "fasta"):
            seq_num = record.id
            peptide = str(record.seq)
            epitopes = pvactools.lib.run_utils.determine_neoepitopes(peptide, epitope_length)
            all_epitopes.extend(epitopes.values())
        all_epitopes = list(set(all_epitopes))

        if len(all_epitopes) > 0:
            tmp_input_file = tempfile.NamedTemporaryFile('w', dir=tmp_dir, delete=False)
            output_dir = tempfile.TemporaryDirectory(dir=tmp_dir)
            for epitope in all_epitopes:
                tmp_input_file.write("{},{}\n".format(epitope, allele.replace(':', '')))
            tmp_input_file.close()
            arguments = ['deepimmuno-cnn', '--mode', 'multiple', '--intdir', tmp_input_file.name, '--outdir', output_dir.name]
            stderr_fh = tempfile.NamedTemporaryFile('w', dir=tmp_dir, delete=False)
            try:
                response = run(arguments, check=True, stdout=DEVNULL, stderr=stderr_fh)
            except:
                stderr_fh.close()
                with open(stderr_fh.name, 'r') as fh:
                    err = fh.read()
                os.unlink(stderr_fh.name)
                raise Exception("An error occurred while calling DeepImmuno:\n{}".format(err))
            stderr_fh.close()
            os.unlink(stderr_fh.name)
            os.unlink(tmp_input_file.name)
            tmp_output_file_name = os.path.join(output_dir.name, "deepimmuno-cnn-result.txt")
            df = pd.read_csv(tmp_output_file_name, sep="\t")
            output_dir.cleanup()
            for record in SeqIO.parse(input_file, "fasta"):
                seq_num = record.id
                peptide = str(record.seq)
                epitopes = pvactools.lib.run_utils.determine_neoepitopes(peptide, epitope_length)
                for start, epitope in epitopes.items():
                    epitope_df = df[df['peptide'] == epitope]
                    epitope_df['seq_num'] = seq_num
                    epitope_df['start'] = start
                    epitope_df['allele'] = allele
                    results = pd.concat((results, epitope_df), axis=0)
        return (results, 'pandas')


class BigMHC(metaclass=ABCMeta):
    def valid_allele_names(self):
        base_dir          = os.path.abspath(os.path.join(os.path.dirname(os.path.realpath(__file__)), '..'))
        alleles_dir       = os.path.join(base_dir, 'supporting_files', 'alleles', 'class_i')
        alleles_file_name = os.path.join(alleles_dir, "BigMHC.txt")
        with open(alleles_file_name, 'r') as fh:
            return list(filter(None, fh.read().split('\n')))

    def check_length_valid_for_allele(self, length, allele):
        return True

    def valid_lengths_for_allele(self, allele):
        return [8,9,10,11,12,13,14,15]

    def predict_bigmhc(self, bigmhc_type, input_file, allele, epitope_length, iedb_executable_path, iedb_retries, tmp_dir=None, log_dir=None):
        results = pd.DataFrame()
        all_epitopes = []
        for record in SeqIO.parse(input_file, "fasta"):
            seq_num = record.id
            peptide = str(record.seq)
            epitopes = pvactools.lib.run_utils.determine_neoepitopes(peptide, epitope_length)
            all_epitopes.extend(epitopes.values())
        all_epitopes = list(set(all_epitopes))

        if len(all_epitopes) > 0:
            tmp_input_file = tempfile.NamedTemporaryFile('w', dir=tmp_dir, delete=False)
            for epitope in all_epitopes:
                tmp_input_file.write("{}\n".format(epitope))
            tmp_input_file.close()
            tmp_output_file = tempfile.NamedTemporaryFile('r', dir=tmp_dir, delete=False)
            arguments = ['bigmhc_predict', '-a', allele, '-i', tmp_input_file.name, '-p', '0', '-c', '0', '-o', tmp_output_file.name, '-m', bigmhc_type, '-d', 'cpu']
            stderr_fh = tempfile.NamedTemporaryFile('w', dir=tmp_dir, delete=False)
            try:
                response = run(arguments, check=True, stdout=DEVNULL, stderr=stderr_fh)
            except:
                stderr_fh.close()
                with open(stderr_fh.name, 'r') as fh:
                    err = fh.read()
                os.unlink(stderr_fh.name)
                raise Exception("An error occurred while calling BigMHC:\n{}".format(err))
            stderr_fh.close()
            os.unlink(stderr_fh.name)
            os.unlink(tmp_input_file.name)
            tmp_output_file.close()
            df = pd.read_csv(tmp_output_file.name)
            df.rename(columns={
                'pep': 'peptide',
                'mhc': 'allele',
            }, inplace=True)
            os.unlink(tmp_output_file.name)
            for record in SeqIO.parse(input_file, "fasta"):
                seq_num = record.id
                peptide = str(record.seq)
                epitopes = pvactools.lib.run_utils.determine_neoepitopes(peptide, epitope_length)
                for start, epitope in epitopes.items():
                    epitope_df = df[df['peptide'] == epitope]
                    epitope_df['seq_num'] = seq_num
                    epitope_df['start'] = start
                    results = pd.concat((results, epitope_df), axis=0)
        return (results, 'pandas')

class BigMHC_EL(BigMHC, MHCI):
    def predict(self, input_file, allele, epitope_length, iedb_executable_path, iedb_retries, tmp_dir=None, log_dir=None):
        return self.predict_bigmhc('el', input_file, allele, epitope_length, iedb_executable_path, iedb_retries, tmp_dir=None, log_dir=None)

class BigMHC_IM(BigMHC, MHCI):
    def predict(self, input_file, allele, epitope_length, iedb_executable_path, iedb_retries, tmp_dir=None, log_dir=None):
        return self.predict_bigmhc('im', input_file, allele, epitope_length, iedb_executable_path, iedb_retries, tmp_dir=None, log_dir=None)

class MHCflurry(MHCI):
    def valid_allele_names(self):
        base_dir          = os.path.abspath(os.path.join(os.path.dirname(os.path.realpath(__file__)), '..'))
        alleles_dir       = os.path.join(base_dir, 'supporting_files', 'alleles', 'class_i')
        alleles_file_name = os.path.join(alleles_dir, "MHCflurry.txt")
        with open(alleles_file_name, 'r') as fh:
            return list(filter(None, fh.read().split('\n')))

    def check_length_valid_for_allele(self, length, allele):
        return True

    def valid_lengths_for_allele(self, allele):
        return [8,9,10,11,12,13,14,15]

    def predict(self, input_file, allele, epitope_length, iedb_executable_path, iedb_retries, tmp_dir=None, log_dir=None):
        results = pd.DataFrame()
        all_epitopes = []
        for record in SeqIO.parse(input_file, "fasta"):
            seq_num = record.id
            peptide = str(record.seq)
            epitopes = pvactools.lib.run_utils.determine_neoepitopes(peptide, epitope_length)
            all_epitopes.extend(epitopes.values())

        all_epitopes = list(set(all_epitopes))
        if len(all_epitopes) > 0:
            tmp_output_file = tempfile.NamedTemporaryFile('r', dir=tmp_dir, delete=False)
            arguments = ["mhcflurry-predict", "--alleles", allele, "--out", tmp_output_file.name, "--peptides"]
            arguments.extend(all_epitopes)
            stderr_fh = tempfile.NamedTemporaryFile('w', dir=tmp_dir, delete=False)
            try:
                response = run(arguments, check=True, stdout=DEVNULL, stderr=stderr_fh)
            except:
                stderr_fh.close()
                with open(stderr_fh.name, 'r') as fh:
                    err = fh.read()
                os.unlink(stderr_fh.name)
                raise Exception("An error occurred while calling MHCflurry:\n{}".format(err))
            stderr_fh.close()
            os.unlink(stderr_fh.name)
            tmp_output_file.close()
            df = pd.read_csv(tmp_output_file.name)
            os.unlink(tmp_output_file.name)
            df.rename(columns={
                'mhcflurry_prediction': 'ic50',
                'mhcflurry_affinity': 'ic50',
                'mhcflurry_prediction_percentile': 'percentile',
                'mhcflurry_affinity_percentile': 'percentile'
            }, inplace=True)
            for record in SeqIO.parse(input_file, "fasta"):
                seq_num = record.id
                peptide = str(record.seq)
                epitopes = pvactools.lib.run_utils.determine_neoepitopes(peptide, epitope_length)
                for start, epitope in epitopes.items():
                    epitope_df = df[df['peptide'] == epitope]
                    epitope_df['seq_num'] = seq_num
                    epitope_df['start'] = start
                    results = pd.concat((results, epitope_df), axis=0)
        return (results, 'pandas')

class MHCflurryEL(MHCflurry):
    pass

class MixMHCpred(MHCI):
    def valid_allele_names(self):
        base_dir          = os.path.abspath(os.path.join(os.path.dirname(os.path.realpath(__file__)), '..'))
        alleles_dir       = os.path.join(base_dir, 'supporting_files', 'alleles', 'class_i')
        alleles_file_name = os.path.join(alleles_dir, "MixMHCpred.txt")
        with open(alleles_file_name, 'r') as fh:
            return list(filter(None, fh.read().split('\n')))

    def check_length_valid_for_allele(self, length, allele):
        return True

    def valid_lengths_for_allele(self, allele):
        return [8,9,10,11,12,13,14]

    def predict(self, input_file, allele, epitope_length, iedb_executable_path, iedb_retries, tmp_dir=None, log_dir=None):
        results = pd.DataFrame()
        all_epitopes = []
        for record in SeqIO.parse(input_file, "fasta"):
            seq_num = record.id
            peptide = str(record.seq)
            epitopes = pvactools.lib.run_utils.determine_neoepitopes(peptide, epitope_length)
            all_epitopes.extend(epitopes.values())

        all_epitopes = list(set(all_epitopes))
        if len(all_epitopes) > 0:
            tmp_input_file = tempfile.NamedTemporaryFile('w', dir=tmp_dir, delete=False)
            for epitope in all_epitopes:
                tmp_input_file.write("{}\n".format(epitope))
            tmp_input_file.close()
            tmp_output_file = tempfile.NamedTemporaryFile('r', dir=tmp_dir, delete=False)
            arguments = ["MixMHCpred", "-i", tmp_input_file.name, "-o", tmp_output_file.name, "-a", allele]
            stderr_fh = tempfile.NamedTemporaryFile('w', dir=tmp_dir, delete=False)
            try:
                response = run(arguments, check=True, stdout=DEVNULL, stderr=stderr_fh)
            except:
                stderr_fh.close()
                with open(stderr_fh.name, 'r') as fh:
                    err = fh.read()
                os.unlink(stderr_fh.name)
                raise Exception("An error occurred while calling MixMHCpred:\n{}".format(err))
            stderr_fh.close()
            os.unlink(stderr_fh.name)
            tmp_output_file.close()
            df = pd.read_csv(tmp_output_file.name, sep="\t", skiprows=11)
            os.unlink(tmp_output_file.name)
            df.rename(columns={
                'Score_bestAllele': 'score',
                '%Rank_bestAllele': 'percentile',
                'Peptide': 'peptide',
            }, inplace=True)
            for record in SeqIO.parse(input_file, "fasta"):
                seq_num = record.id
                peptide = str(record.seq)
                epitopes = pvactools.lib.run_utils.determine_neoepitopes(peptide, epitope_length)
                for start, epitope in epitopes.items():
                    epitope_df = df[df['peptide'] == epitope]
                    epitope_df['seq_num'] = seq_num
                    epitope_df['start'] = start
                    epitope_df['allele'] = allele
                    results = pd.concat((results, epitope_df), axis=0)
        return (results, 'pandas')

class PRIME(MHCI):
    def valid_allele_names(self):
        base_dir          = os.path.abspath(os.path.join(os.path.dirname(os.path.realpath(__file__)), '..'))
        alleles_dir       = os.path.join(base_dir, 'supporting_files', 'alleles', 'class_i')
        alleles_file_name = os.path.join(alleles_dir, "PRIME.txt")
        with open(alleles_file_name, 'r') as fh:
            return list(filter(None, fh.read().split('\n')))

    def check_length_valid_for_allele(self, length, allele):
        return True

    def valid_lengths_for_allele(self, allele):
        return [8,9,10,11,12,13,14]

    def predict(self, input_file, allele, epitope_length, iedb_executable_path, iedb_retries, tmp_dir=None, log_dir=None):
        results = pd.DataFrame()
        all_epitopes = []
        for record in SeqIO.parse(input_file, "fasta"):
            seq_num = record.id
            peptide = str(record.seq)
            epitopes = pvactools.lib.run_utils.determine_neoepitopes(peptide, epitope_length)
            all_epitopes.extend(epitopes.values())

        all_epitopes = list(set(all_epitopes))
        if len(all_epitopes) > 0:
            tmp_input_file = tempfile.NamedTemporaryFile('w', dir=tmp_dir, delete=False)
            for epitope in all_epitopes:
                tmp_input_file.write("{}\n".format(epitope))
            tmp_input_file.close()
            tmp_output_file = tempfile.NamedTemporaryFile('r', dir=tmp_dir, delete=False)
            if allele.startswith('HLA'):
                prime_allele = allele.replace("HLA-", "").replace("*", "").replace(":", "")
            else:
                prime_allele = allele
            arguments = ["PRIME", "-i", tmp_input_file.name, "-o", tmp_output_file.name, "-a", prime_allele, "-mix", "MixMHCpred"]
            stderr_fh = tempfile.NamedTemporaryFile('w', dir=tmp_dir, delete=False)
            try:
                response = run(arguments, check=True, stdout=DEVNULL, stderr=stderr_fh)
            except:
                stderr_fh.close()
                with open(stderr_fh.name, 'r') as fh:
                    err = fh.read()
                os.unlink(stderr_fh.name)
                raise Exception("An error occurred while calling PRIME:\n{}".format(err))
            stderr_fh.close()
            os.unlink(stderr_fh.name)
            tmp_output_file.close()
            df = pd.read_csv(tmp_output_file.name, sep="\t", skiprows=11)
            os.unlink(tmp_output_file.name)
            df.rename(columns={
                'Score_bestAllele': 'score',
                '%Rank_bestAllele': 'percentile',
                'Peptide': 'peptide',
            }, inplace=True)
            for record in SeqIO.parse(input_file, "fasta"):
                seq_num = record.id
                peptide = str(record.seq)
                epitopes = pvactools.lib.run_utils.determine_neoepitopes(peptide, epitope_length)
                for start, epitope in epitopes.items():
                    epitope_df = df[df['peptide'] == epitope]
                    epitope_df['seq_num'] = seq_num
                    epitope_df['start'] = start
                    epitope_df['allele'] = allele
                    results = pd.concat((results, epitope_df), axis=0)
        return (results, 'pandas')

class TLBind(MHCI):
    def valid_allele_names(self):
        base_dir          = os.path.abspath(os.path.join(os.path.dirname(os.path.realpath(__file__)), '..'))
        alleles_dir       = os.path.join(base_dir, 'supporting_files', 'alleles', 'class_i')
        alleles_file_name = os.path.join(alleles_dir, "TL-MHC.txt")
        with open(alleles_file_name, 'r') as fh:
            return list(filter(None, fh.read().split('\n')))

    def check_length_valid_for_allele(self, length, allele):
        return True

    def valid_lengths_for_allele(self, allele):
        return [8,9,10,11,12,13,14,15]

    def predict(self, input_file, allele, epitope_length, iedb_executable_path, iedb_retries, tmp_dir=None, log_dir=None):
        results = pd.DataFrame()
        all_epitopes = []
        for record in SeqIO.parse(input_file, "fasta"):
            seq_num = record.id
            peptide = str(record.seq)
            epitopes = pvactools.lib.run_utils.determine_neoepitopes(peptide, epitope_length)
            all_epitopes.extend(epitopes.values())

        all_epitopes = list(set(all_epitopes))
        if len(all_epitopes) > 0:
            tmp_input_file = tempfile.NamedTemporaryFile('w', dir=tmp_dir, delete=False)
            writer = csv.writer(tmp_input_file)
            writer.writerow(['allele', 'peptide'])
            for epitope in all_epitopes:
                writer.writerow([allele, epitope])
            tmp_input_file.close()
            tmp_output_file = tempfile.NamedTemporaryFile('r', dir=tmp_dir, delete=False)
            arguments = ["TLBind.py", tmp_input_file.name, "--out", tmp_output_file.name]
            stderr_fh = tempfile.NamedTemporaryFile('w', dir=tmp_dir, delete=False)
            try:
                response = run(arguments, check=True, stdout=DEVNULL, stderr=stderr_fh)
            except:
                stderr_fh.close()
                with open(stderr_fh.name, 'r') as fh:
                    err = fh.read()
                os.unlink(stderr_fh.name)
                raise Exception("An error occurred while calling TLBind:\n{}".format(err))
            stderr_fh.close()
            os.unlink(stderr_fh.name)
            tmp_output_file.close()
            df = pd.read_csv(tmp_output_file.name, sep=",")
            os.unlink(tmp_output_file.name)
            for record in SeqIO.parse(input_file, "fasta"):
                seq_num = record.id
                peptide = str(record.seq)
                epitopes = pvactools.lib.run_utils.determine_neoepitopes(peptide, epitope_length)
                for start, epitope in epitopes.items():
                    epitope_df = df[df['peptide'] == epitope]
                    epitope_df['seq_num'] = seq_num
                    epitope_df['start'] = start
                    epitope_df['allele'] = allele
                    results = pd.concat((results, epitope_df), axis=0)
        return (results, 'pandas')

class TLImm(MHCI):
    def valid_allele_names(self):
        base_dir          = os.path.abspath(os.path.join(os.path.dirname(os.path.realpath(__file__)), '..'))
        alleles_dir       = os.path.join(base_dir, 'supporting_files', 'alleles', 'class_i')
        alleles_file_name = os.path.join(alleles_dir, "TL-MHC.txt")
        with open(alleles_file_name, 'r') as fh:
            return list(filter(None, fh.read().split('\n')))

    def check_length_valid_for_allele(self, length, allele):
        return True

    def valid_lengths_for_allele(self, allele):
        return [8,9,10,11,12,13,14,15]

    def predict(self, input_file, allele, epitope_length, iedb_executable_path, iedb_retries, tmp_dir=None, log_dir=None):
        results = pd.DataFrame()
        all_epitopes = []
        for record in SeqIO.parse(input_file, "fasta"):
            seq_num = record.id
            peptide = str(record.seq)
            epitopes = pvactools.lib.run_utils.determine_neoepitopes(peptide, epitope_length)
            all_epitopes.extend(epitopes.values())

        all_epitopes = list(set(all_epitopes))
        if len(all_epitopes) > 0:
            tmp_input_file = tempfile.NamedTemporaryFile('w', dir=tmp_dir, delete=False)
            writer = csv.writer(tmp_input_file)
            writer.writerow(['allele', 'peptide'])
            for epitope in all_epitopes:
                writer.writerow([allele, epitope])
            tmp_input_file.close()
            tmp_output_file = tempfile.NamedTemporaryFile('r', dir=tmp_dir, delete=False)
            arguments = ["TLImm.py", tmp_input_file.name, "--out", tmp_output_file.name]
            stderr_fh = tempfile.NamedTemporaryFile('w', dir=tmp_dir, delete=False)
            try:
                response = run(arguments, check=True, stdout=DEVNULL, stderr=stderr_fh)
            except:
                stderr_fh.close()
                with open(stderr_fh.name, 'r') as fh:
                    err = fh.read()
                os.unlink(stderr_fh.name)
                raise Exception("An error occurred while calling TLImm:\n{}".format(err))
            stderr_fh.close()
            os.unlink(stderr_fh.name)
            tmp_output_file.close()
            df = pd.read_csv(tmp_output_file.name, sep=",")
            os.unlink(tmp_output_file.name)
            for record in SeqIO.parse(input_file, "fasta"):
                seq_num = record.id
                peptide = str(record.seq)
                epitopes = pvactools.lib.run_utils.determine_neoepitopes(peptide, epitope_length)
                for start, epitope in epitopes.items():
                    epitope_df = df[df['peptide'] == epitope]
                    epitope_df['seq_num'] = seq_num
                    epitope_df['start'] = start
                    epitope_df['allele'] = allele
                    results = pd.concat((results, epitope_df), axis=0)
        return (results, 'pandas')

class MHCnuggetsI(MHCI, MHCnuggets):
    def valid_allele_names(self):
        return self.valid_allele_names_for_class('class_i')

    def valid_lengths_for_allele(self, allele):
        return [8,9,10,11,12,13,14,15]

    def mhcnuggets_allele(self, allele):
        return allele.replace('*', '')

    def predict(self, input_file, allele, epitope_length, iedb_executable_path, iedb_retries, tmp_dir=None, log_dir=None):
        return MHCnuggets.predict(self, input_file, allele, epitope_length, iedb_executable_path, iedb_retries, 'I', tmp_dir=tmp_dir)

class IEDBMHCI(MHCI, IEDB, metaclass=ABCMeta):
    @property
    def url(self):
        return 'http://tools-cluster-interface.iedb.org/tools_api/mhci/'

    def parse_iedb_allele_file(self):
        #Ultimately we probably want this method to call out to IEDB but their command is currently broken
        #curl --data "method=ann&species=human" http://tools-api.iedb.org/tools_api/mhci/
        base_dir               = os.path.abspath(os.path.join(os.path.dirname(os.path.realpath(__file__)), '..'))
        alleles_dir            = os.path.join(base_dir, 'supporting_files', 'alleles', 'class_i')
        iedb_alleles_file_name = os.path.join(alleles_dir, "%s.tsv" % self.iedb_prediction_method)
        alleles = {}
        with open(iedb_alleles_file_name) as iedb_alleles_file:
            tsv_reader = csv.DictReader(iedb_alleles_file, delimiter='\t')
            for row in tsv_reader:
                allele = row['MHC']
                if allele not in alleles.keys():
                    alleles[allele] = []
                alleles[allele].append(int(row['PeptideLength']))
        return alleles

    def valid_allele_names(self):
        method = self.iedb_prediction_method
        if not self.valid_allele_names_dict:
            self.valid_allele_names_dict = self.parse_iedb_allele_file()
        return self.valid_allele_names_dict.keys()

    def valid_lengths_for_allele(self, allele):
        method = self.iedb_prediction_method
        if not self.valid_allele_names_dict:
            self.valid_allele_names_dict = self.parse_iedb_allele_file()
        if allele in self.valid_allele_names_dict:
            return self.valid_allele_names_dict[allele]
        else:
            return []

    def check_length_valid_for_allele(self, length, allele):
        valid_lengths = self.valid_lengths_for_allele(allele)
        if length not in valid_lengths:
            sys.exit("Length %s not valid for allele %s and method %s." % (length, allele, self.iedb_prediction_method))

    def iedb_executable_params(self, iedb_executable_path, method, allele, input_file, epitope_length):
        return [iedb_executable_path, method, allele, str(epitope_length), input_file]

class NetMHC(IEDBMHCI):
    @property
    def iedb_prediction_method(self):
        return 'ann'

class NetMHCpan(IEDBMHCI):
    @property
    def iedb_prediction_method(self):
        return 'netmhcpan'

class NetMHCpanEL(IEDBMHCI):
    @property
    def iedb_prediction_method(self):
        return 'netmhcpan_el'

class SMMPMBEC(IEDBMHCI):
    @property
    def iedb_prediction_method(self):
        return 'smmpmbec'

class SMM(IEDBMHCI):
    @property
    def iedb_prediction_method(self):
        return 'smm'

class NetMHCcons(IEDBMHCI):
    @property
    def iedb_prediction_method(self):
        return 'netmhccons'

class PickPocket(IEDBMHCI):
    @property
    def iedb_prediction_method(self):
        return 'pickpocket'

class MHCII(PredictionClass, metaclass=ABCMeta):
    @property
    def needs_epitope_length(self):
        return False

class MHCnuggetsII(MHCII, MHCnuggets):
    def valid_allele_names(self):
        return self.valid_allele_names_for_class('class_ii')

    def valid_lengths_for_allele(self, allele):
        return [11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30]

    def mhcnuggets_allele(self,allele):
        return "HLA-{}".format(allele).replace('*', '')

    def predict(self, input_file, allele, epitope_length, iedb_executable_path, iedb_retries, tmp_dir=None, log_dir=None):
        return MHCnuggets.predict(self, input_file, allele, epitope_length, iedb_executable_path, iedb_retries, 'II', tmp_dir=tmp_dir)

class IEDBMHCII(MHCII, IEDB, metaclass=ABCMeta):
    @property
    def url(self):
        return 'http://tools-cluster-interface.iedb.org/tools_api/mhcii/'

    def parse_iedb_allele_file(self):
        #Ultimately we probably want this method to call out to IEDB but their command is currently broken
        #curl --data "method=ann&species=human" http://tools-api.iedb.org/tools_api/mhci/
        file_name = next(
            (name for name in ["netmhciipan", "netmhciipan_el"] if name in self.iedb_prediction_method),
            self.iedb_prediction_method
        )
        base_dir               = os.path.abspath(os.path.join(os.path.dirname(os.path.realpath(__file__)), '..'))
        alleles_dir            = os.path.join(base_dir, 'supporting_files', 'alleles', 'class_ii')
        iedb_alleles_file_name = os.path.join(alleles_dir, "%s.tsv" % file_name)
        alleles = []
        with open(iedb_alleles_file_name) as iedb_alleles_file:
            for row in iedb_alleles_file:
                alleles.append(row.rstrip())
        return alleles

    def valid_lengths_for_allele(self, allele):
        return [11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30]

    def valid_allele_names(self):
        method = self.iedb_prediction_method
        if not self.valid_allele_names_dict:
            self.valid_allele_names_dict = self.parse_iedb_allele_file()
        return self.valid_allele_names_dict

    def iedb_executable_params(self, iedb_executable_path, method, allele, input_file, epitope_length):
        allele = allele.replace('-DPB', '/DPB').replace('-DQB', '/DQB')
        return [iedb_executable_path, method, allele, input_file, str(epitope_length)]

class NetMHCIIVersion:
    netmhciipan_version = None

class ImmuScope_IM(MHCII):
    immuscope_score_col = 'ImmuScope_IM'

    def resolved_immuscope_weights_dir(self):
        immu_scope_weights_dir = os.environ.get('IMMU_SCOPE_WEIGHTS_DIR')
        xdg_data_home = os.environ.get('XDG_DATA_HOME')
        if immu_scope_weights_dir:
            return immu_scope_weights_dir
        elif xdg_data_home:
            return os.path.join(xdg_data_home, 'ImmuScope', 'weights')
        else:
            return os.path.join(os.path.expanduser('~/.local/share'), 'ImmuScope', 'weights')

    def valid_allele_names(self):
        """Return allele names supported by ImmuScope.

        Allele support is maintained as a static list in
        `tools/pvacseq/iedb_alleles/class_ii/Immuscope.txt`.
        """

        base_dir = os.path.abspath(os.path.join(os.path.dirname(os.path.realpath(__file__)), '..'))
        alleles_dir = os.path.join(base_dir, 'supporting_files', 'alleles', 'class_ii')
        alleles_file_name = os.path.join(alleles_dir, 'Immuscope.txt')
        with open(alleles_file_name, 'r') as fh:
            return list(filter(None, (line.strip() for line in fh)))

    def valid_lengths_for_allele(self, allele):
        return [11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30]

    def check_length_valid_for_allele(self, length, allele):
        if length not in self.valid_lengths_for_allele(allele):
            sys.exit(
                "Epitope length %s not supported for method %s. Valid lengths are: %s" % (
                    length,
                    self.__class__.__name__,
                    ','.join(map(str, self.valid_lengths_for_allele(allele)))
                )
            )

    def predict(self, input_file, allele, epitope_length, iedb_executable_path, iedb_retries, tmp_dir=None, log_dir=None):
        weights_dir = self.resolved_immuscope_weights_dir()
        if not os.path.isdir(os.path.join(weights_dir, 'IM')):
            raise Exception(
                "ImmuScope weights directory not found at {}. "
                "Install weights (e.g. run `immuscope-download-weights`) or set IMMU_SCOPE_WEIGHTS_DIR.".format(weights_dir)
            )

        results = pd.DataFrame()

        metadata_rows = []
        unique_pairs = set()
        for record in SeqIO.parse(input_file, "fasta"):
            seq_num = record.id
            peptide = str(record.seq)
            epitopes = pvactools.lib.run_utils.determine_neoepitopes(peptide, epitope_length)
            for start, epitope in epitopes.items():
                metadata_rows.append({
                    'allele': allele,
                    'peptide': epitope,
                    'seq_num': seq_num,
                    'start': start,
                })
                unique_pairs.add((allele, epitope))

        all_epitopes = [peptide for _, peptide in unique_pairs]

        if len(all_epitopes) == 0:
            return (results, 'pandas')

        tmp_input_file = tempfile.NamedTemporaryFile('w', dir=tmp_dir, delete=False, newline='')
        writer = csv.writer(tmp_input_file, delimiter='\t', lineterminator='\n')
        writer.writerow(["allele", "peptide", "seq_num", "start"])
        for epitope in all_epitopes:
            writer.writerow([allele, epitope, "", ""])
        tmp_input_file.close()

        tmp_output_file = tempfile.NamedTemporaryFile('r', dir=tmp_dir, delete=False)
        tmp_output_file.close()

        arguments = [
            'immuscope-wrapper',
            '--input', tmp_input_file.name,
            '--output', tmp_output_file.name,
            '--allele-col', 'allele',
            '--peptide-col', 'peptide',
            '--seq-num-col', 'seq_num',
            '--start-col', 'start',
        ]
        stderr_fh = tempfile.NamedTemporaryFile('w', dir=tmp_dir, delete=False)
        try:
            run(arguments, check=True, stdout=DEVNULL, stderr=stderr_fh)
        except:
            stderr_fh.close()
            with open(stderr_fh.name, 'r') as fh:
                err = fh.read()
            os.unlink(stderr_fh.name)
            os.unlink(tmp_input_file.name)
            if os.path.exists(tmp_output_file.name):
                os.unlink(tmp_output_file.name)
            raise Exception("An error occurred while calling ImmuScope:\n{}".format(err))
        stderr_fh.close()
        os.unlink(stderr_fh.name)
        os.unlink(tmp_input_file.name)

        df = pd.read_csv(tmp_output_file.name, sep='\t')
        os.unlink(tmp_output_file.name)

        # Wrapper emits: allele peptide tgt len ImmuScope_IM seq_num start
        if self.immuscope_score_col not in df.columns:
            raise Exception(
                "ImmuScope wrapper output missing expected score column '{}'. Found columns: {}".format(
                    self.immuscope_score_col,
                    ','.join(df.columns),
                )
            )

        required_columns = {'allele', 'peptide', self.immuscope_score_col}
        missing_columns = required_columns.difference(df.columns)
        if missing_columns:
            raise Exception(
                "ImmuScope wrapper output missing expected columns {}. Found columns: {}".format(
                    ','.join(sorted(missing_columns)),
                    ','.join(df.columns),
                )
            )

        metadata_df = pd.DataFrame(metadata_rows)
        score_df = df.drop(columns=[col for col in ['seq_num', 'start'] if col in df.columns])
        results = metadata_df.merge(
            score_df,
            on=['allele', 'peptide'],
            how='left',
            validate='many_to_one',
        )

        ordered_columns = [
            col for col in ['allele', 'peptide', 'tgt', 'len', self.immuscope_score_col, 'seq_num', 'start']
            if col in results.columns
        ]
        remaining_columns = [col for col in results.columns if col not in ordered_columns]
        results = results[ordered_columns + remaining_columns]

        return (results, 'pandas')

class NetMHCIIpan(IEDBMHCII):
    @property
    def iedb_prediction_method(self):
        if NetMHCIIVersion.netmhciipan_version in ['4.0', '4.2', '4.3']:
            return 'netmhciipan_ba-' + NetMHCIIVersion.netmhciipan_version
        return 'netmhciipan_ba'

class NetMHCIIpanEL(IEDBMHCII):
    @property
    def iedb_prediction_method(self):
        if NetMHCIIVersion.netmhciipan_version in ['4.0', '4.2', '4.3']:
            return 'netmhciipan_el-' + NetMHCIIVersion.netmhciipan_version
        return 'netmhciipan_el'

class NNalign(IEDBMHCII):
    @property
    def iedb_prediction_method(self):
        return 'nn_align'

class SMMalign(IEDBMHCII):
    @property
    def iedb_prediction_method(self):
        return 'smm_align'

class MixMHC2pred(MHCII):
    def valid_allele_names(self):
        base_dir          = os.path.abspath(os.path.join(os.path.dirname(os.path.realpath(__file__)), '..'))
        alleles_dir       = os.path.join(base_dir, 'supporting_files', 'alleles', 'class_ii')
        alleles_file_name = os.path.join(alleles_dir, "MixMHC2pred.tsv")
        alleles           = []
        with open(alleles_file_name) as alleles_file:
            tsv_reader = csv.DictReader(alleles_file, delimiter='\t')
            for row in tsv_reader:
                alleles.append(row['OfficialName'])
        return alleles

    def check_length_valid_for_allele(self, length, allele):
        return True

    def valid_lengths_for_allele(self, allele):
        return [12,13,14,15,16,17,18,19,20,21]

    def predict(self, input_file, allele, epitope_length, iedb_executable_path, iedb_retries, tmp_dir=None, log_dir=None):
        results = pd.DataFrame()
        all_epitopes = []
        for record in SeqIO.parse(input_file, "fasta"):
            seq_num = record.id
            peptide = str(record.seq)
            epitopes = pvactools.lib.run_utils.determine_neoepitopes(peptide, epitope_length)
            all_epitopes.extend(epitopes.values())

        all_epitopes = list(set(all_epitopes))
        if len(all_epitopes) > 0:
            tmp_input_file = tempfile.NamedTemporaryFile('w', dir=tmp_dir, delete=False)
            for epitope in all_epitopes:
                tmp_input_file.write("{}\n".format(epitope))
            tmp_input_file.close()
            tmp_output_file = tempfile.NamedTemporaryFile('r', dir=tmp_dir, delete=False)
            base_dir          = os.path.abspath(os.path.join(os.path.dirname(os.path.realpath(__file__)), '..'))
            alleles_dir       = os.path.join(base_dir, 'supporting_files', 'alleles', 'class_ii')
            alleles_file_name = os.path.join(alleles_dir, "MixMHC2pred.tsv")
            with open(alleles_file_name) as alleles_file:
                tsv_reader = csv.DictReader(alleles_file, delimiter='\t')
                for row in tsv_reader:
                    if allele == row['OfficialName']:
                        mixmhc2pred_allele = row['AlleleName']
                        break
            if sys.platform == "darwin":
                arguments = ["MixMHC2pred"]
            else:
                arguments = ["MixMHC2pred_unix"]
            arguments.extend(["-i", tmp_input_file.name, "-o", tmp_output_file.name, "-a", mixmhc2pred_allele, "--no_context", "--extra_out"])
            stderr_fh = tempfile.NamedTemporaryFile('w', dir=tmp_dir, delete=False)
            try:
                response = run(arguments, check=True, stdout=DEVNULL, stderr=stderr_fh)
            except:
                stderr_fh.close()
                with open(stderr_fh.name, 'r') as fh:
                    err = fh.read()
                os.unlink(stderr_fh.name)
                raise Exception("An error occurred while calling MixMHC2pred:\n{}".format(err))
            stderr_fh.close()
            os.unlink(stderr_fh.name)
            tmp_output_file.close()
            df = pd.read_csv(tmp_output_file.name, sep="\t", skiprows=19)
            os.unlink(tmp_output_file.name)
            df.rename(columns={
                '%Rank_best': 'percentile',
                'Peptide': 'peptide',
                f'Score_{mixmhc2pred_allele}': 'score',
            }, inplace=True)
            for record in SeqIO.parse(input_file, "fasta"):
                seq_num = record.id
                peptide = str(record.seq)
                epitopes = pvactools.lib.run_utils.determine_neoepitopes(peptide, epitope_length)
                for start, epitope in epitopes.items():
                    epitope_df = df[df['peptide'] == epitope]
                    epitope_df['seq_num'] = seq_num
                    epitope_df['start'] = start
                    epitope_df['allele'] = allele
                    results = pd.concat((results, epitope_df), axis=0)
        return (results, 'pandas')
