import yaml
import os, sys
import collections
import datetime
from gwpy.time import tconvert, from_gps


def newProjectInteractive(folder,run_dict):
   Params=collections.namedtuple('Params', 'folder run start stop calib')

   run = input('test')
   try:
      run = input('Run: ')
      run=run
   except ValueError:
      run=0
      
   if run_dict.get(run):
      my_dict=run_dict.get(run)
      start=my_dict.get('START')
      stop=my_dict.get('STOP')
      if stop == -1:
         stop=tconvert('now')
   else:
      print('run ' + run + ' not found')
      start=''
      stop=''
        
   try:
      input=input('Start [{}]: '.format(start))
      input=input or start
   except ValueError:
      input=0

   start=input

   try:
      input=input('Stop [{}]: '.format(stop))
      input=input or stop
   except ValueError:
      input=0

   stop=input

   try:
      input= input('Calib [C00 C01 or C02]: ')
      input=input
   except ValueError:
      input = 0
      
   calib=input

   myproject_params=Params(folder=folder,run=run,start=start,stop=stop,calib=calib)

   return(myproject_params)

def project (folder):
   try:
      os.mkdir(folder)
   except OSError:
      print('folder ({}) already exist'.format(folder))
      #        exit(1)
      
   gcfg_dict = yaml.load(open(os.environ["STAMPASDIR"] + '/config/config.yml'))
   pcfg_dict = yaml.load(open(os.environ["STAMPASDIR"] + '/config/params.yml'))
   dcfg_dict = yaml.load(open(os.environ["STAMPASDIR"] + '/config/dag.yml'))
   scfg_dict = yaml.load(open(os.environ["STAMPASDIR"] + '/config/segments.yml'))
   rcfg_dict = yaml.load(open(os.environ["STAMPASDIR"] + '/config/run.yml'))
   
   myproject=newProjectInteractive(folder,rcfg_dict)
   

   try:
      os.chdir(folder)
   except OSError:
      print("cant move to folder")
      exit(1)

   # Create the directories
   os.mkdir(gcfg_dict.get('PARAMS_DIR'))
   os.mkdir(gcfg_dict.get('REPORT_DIR'))
   os.mkdir(gcfg_dict.get("REPORT_DIR") + "/data")
   os.mkdir(gcfg_dict.get('LOG_DIR'))
   os.mkdir(gcfg_dict.get('SEGMENTS_DIR'))
   os.mkdir(gcfg_dict.get('DAG_DIR'))
   os.mkdir(gcfg_dict.get('DAG_DIR') + '/logs')
   os.mkdir(gcfg_dict.get('DAG_DIR') + '/logs/preproc')
   os.mkdir(gcfg_dict.get('DAG_DIR') + '/logs/stage1')
   os.mkdir(gcfg_dict.get('DAG_DIR') + '/logs/stage2')
   
   # copy config files

   for k,value in pcfg_dict.items():
      for key in value:
         my_dict=value[key]
         if my_dict.get('src'):
            src=os.environ["STAMPASDIR"] + '/params/' + my_dict.get('src')
            dest=gcfg_dict.get('PARAMS_DIR') + '/' + my_dict.get('name')
            os.popen('cp ' + src + ' ' + dest)
            #print src,dest
         else:
            for j,v in my_dict.items():
               src=os.environ["STAMPASDIR"] + '/params/' + v.get('src')
               dest=gcfg_dict.get('PARAMS_DIR') + '/' + v.get('name')
               os.popen('cp ' + src + ' ' + dest)
               #print src,dest
               
   # copy dag .sub files
   for k,value in dcfg_dict.items():
      for key in value:
         my_dict=value[key]
         if my_dict.get('src'):
            src=os.environ["STAMPASDIR"] + '/params/' + my_dict.get('src')
            dest=gcfg_dict.get('DAG_DIR') + '/' + my_dict.get('name')
            os.popen('cp ' + src + ' ' + dest)
            #print src,dest
         else:
            raise Exception('No .sub files found in {}'.format(os.environ["STAMPASDIR"] + '/params/'))

   # create analysis file
   print ('create analysis file')
   fid=os.open(gcfg_dict.get('ANALYSIS_FILE'),os.O_CREAT | os.O_RDWR)
   
   os.write(fid,"# Analysis config file\n")
   os.write(fid,"# syntax : yaml\n\n")
   os.write(fid,"# RUN : {}\n".format(myproject.run))
   os.write(fid,"# START : {}\n".format(myproject.start))
   os.write(fid,"# STOP : {}\n".format(myproject.stop))
   os.write(fid,"# CALIBRATION : {}\n".format(myproject.calib))

   os.close(fid)

   # create segment config file        
   print ('create segment config file')
   fid=os.open(scfg_dict.get('SEGMENT_CONFIG'),os.O_CREAT | os.O_RDWR)

   os.write(fid,"# User segments config file\n")
   os.write(fid,"# syntax : yaml\n\n")
   os.write(fid,"# DET : {}\n".format(myproject.run))

   if rcfg_dict[myproject.run][myproject.calib]:
      os.write(fid,"# DET : {}\n".format(rcfg_dict[myproject.run]['DET']))
      os.write(fid,"# CAT : {}\n".format(rcfg_dict[myproject.run][myproject.calib]['CAT']))
      os.write(fid,"# VETO_DEFINER_REPO : {}\n".format(rcfg_dict[myproject.run][myproject.calib]['VETO_DEFINER_REPO']))
      os.write(fid,"# VETO_DEFINER : {}\n".format(rcfg_dict[myproject.run][myproject.calib]['VETO_DEFINER']))
      os.write(fid,"# IFOS_SCIENCE_FLAG : {}\n\n".format(rcfg_dict[myproject.run][myproject.calib]['IFOS_SCIENCE_FLAG']))
   else:
      os.write(fid,"# DET : []\n")
      os.write(fid,"# CAT : []\n")
      os.write(fid,"# VETO_DEFINER_REPO : []\n")
      os.write(fid,"# VETO_DEFINER : []\n")
      os.write(fid,"# IFOS_SCIENCE_FLAG : []\n\n")

   os.close(fid)

   # create meta file
   print ('create meta file')
   fid=os.open(gcfg_dict.get('META_FILE'),os.O_CREAT | os.O_RDWR)

   os.write(fid,"# Meta data file\n")
   os.write(fid,"# syntax : yaml\n")
   os.write(fid,"# file automaticaly generated. Do not modify !\n")
   os.write(fid,"USER : {}\n".format(os.environ["USER"]))
   os.write(fid,"CWD : {}\n".format(os.getcwd()))
   os.write(fid,"HOSTNAME : {}\n".format(os.environ["HOSTNAME"]))
   os.write(fid,"DATE : {}\n".format(datetime.datetime.now()))
   
   os.close(fid)

   print ("Please check all created files and customize the segment file if need be (cat definer file)")

