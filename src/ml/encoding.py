# AD 5/7/2026 ICXC NIKA
"""
this file contains functions for 
encoding data.. and stuff
"""
from ..file_utils import *

class encode_seqs(object):
    """
    AD 5/52026 ICXC NIKA
    one hot encoding for very large sequences.
    I assume you have a .csv file or dataframe
    with all sequences.

    Sklearn and pytorch SUCK!!!

    encoder is taken from Dr. H
    from: https://doi.org/10.1038/s41586-023-06832-9

    """
    def __init__(self,max_len:int=108,alphabet=None,debug:bool=False):
        """
        :param seqs: list-like array of sequences to encode
        :param max_len: length of the vectors for encoding
        :param alphabet: encoder alphabet to use for sequences
        :param debug: run verbose
        """
        self.debug = debug

        if alphabet:
            self.alphabet = alphabet
        else:
            self.alphabet = "ACDEFGHIKLMNPQRSTVWY-"
        self.max_len = max_len

        return

    def encoder(cls,seqs,max_len:int=None,alphabet=None):
        """
        encoder to fit data, params are taken from init if not specified

        Paramters
        ---------
        :param seqs: list-like array of sequences to encode
        :param max_len: length of the vectors for encoding
        :param alphabet: encoder alphabet to use for sequences
        """
        if not alphabet:
            alphabet = "ACDEFGHIKLMNPQRSTVWY-"
        if not max_len:
            max_len = cls.max_len
        msg = "# [ ONE HOT ENCODER ]:"
        db = debugger(msg,tp=cls.debug)
        ###################################################
        # TODO: optimize
        stage = db.db(f"PREPARING INIT ARRY OF SIZE {len(seqs)}x{max_len}x{len(alphabet)} ... ")
        arr = np.zeros([len(seqs), max_len, len(alphabet)],dtype=np.int8)
        for j, seq in enumerate(seqs):
            for i,char in enumerate(seq):
                for k, res in enumerate(alphabet):
                    if char==res:
                        arr[j,i,k]+=1
        stage = db.db(f"FINISHED ENCODING, RESHAPING TO SIZE: {len(seqs)}x{max_len*len(alphabet)}")
        return arr.reshape([len(seqs), max_len*len(alphabet)])
    @staticmethod
    def encode_single(seqs,max_len:int=None,alphabet=None,debug:bool=False):
        """
        encoder to fit single data point, params are taken from init if not specified
        usefull because you can specify max-length and encode one at a time
        for large datasets, or just for fun...

        Paramters
        ---------
        :param seqs: sequence to encode, single str
        :param max_len: length of the vectors for encoding
        :param alphabet: encoder alphabet to use for sequences
        """
        # TODO: optimize for speed and storage, and mem ...

        if not alphabet:
            alphabet = "ACDEFGHIKLMNPQRSTVWY-"

        msg = "# [ SINGLE-ONE HOT ENCODER ]:"
        db = debugger(msg,tp=debug)
        ###################################################
        # TODO: optimize
        stage = db.db(f"PREPARING INIT ARRY OF SIZE {max_len}x{len(alphabet)} ... ")
        # TODO: is it worth init the debugger everytime?
        out_encode = np.zeros([max_len,len(alphabet)],dtype=np.int8)
        """
        arr = np.zeros([max_len, len(alphabet)],dtype=np.int8)
        # OLD for j, seq in enumerate(seqs):
        OLD
        for i,char in enumerate(seqs):
            for k, res in enumerate(alphabet):
                if char==res:
                    arr[i,k]+=1
        return arr.reshape([max_len*len(alphabet)])
        """
        for i,char in enumerate(seqs[:max_len]):
            for k, res in enumerate(alphabet):
                if char==res:
                    out_encode[i,k]+=1
        return out_encode.reshape([max_len*len(alphabet)])

        #########################################################
        stage = db.db(f"FINISHED ENCODING, RESHAPING TO SIZE: {max_len*len(alphabet)}")
        return out_encode
    def encode_to_file(cls,seqs,filename:str=None):
        """
        encode data to an output file.


        Paramters
        ---------
        :param seqs: list-like array of sequences to encode.. can be fid?
        :param seqs: filename to write to, if none then autonamed to "out"

        """
        #TODO: i tried to encode to h5ad file
        #but anndata totally hated it...

        #TODO: add other filetypes, to df?
        msg = "# [ ENCODE TO FILE ]:"
        db = debugger(msg,tp=cls.debug)
        if not filename:
            filename = make_filename()
        else:
            filename = make_filename(filename)
        stage = db.db(f"WILL WRITE TO {filename}")
        ###############################
        #try:
        with open(filename,"w+") as ww:
            for ind,seq in enumerate(seqs):
                # OLD: ww.write("".join(cls.encode_single(seqs=seq,max_len=cls.max_len,alphabet=cls.alphabet))+"\n")
                # OLD: cls.encode_single(seqs=seq,max_len=cls.max_len,alphabet=cls.alphabet).tofile(ww)
                ww.write(f"{ind},{str(cls.encode_single(seqs=seq,max_len=cls.max_len,alphabet=cls.alphabet).tolist())}\n")

        #except Exception as exc:
        #    print("FAILED AT INDEX:",ind)

        stage = db.db(f"FINISHED WRITING TO {filename}")
    #TODO: fix
    @staticmethod
    def read_from_file(filename:str):
        """
        read an encoded sequence from a file in low-mem mode
        kind of useless if youre using Anndata
        """
        return
    ############################### HOUSE-KEEPING
    def __str__(cls) -> str:
        out_str = cls.__repr__().strip("<>") +"\n"
        out_str += "-"*10
        out_str += "\nPARAMETERS \n"
        out_str += "-"*10+"\n"
        for key,val in cls.__dict__.items():
            out_str += f"{key}::{val}\n"
        return out_str

    def __repr__(cls) -> str:
        return f"<ONE-HOT-ENCODER WITH MAX LEN {cls.max_len}>"

