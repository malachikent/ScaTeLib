#/usr/bin/python
# The purpose of this script is solely to update the documentation of the ScaTeLib doc in doc.tex
# It is distributed with and under the same licencse agreement as the rest of ScaTeLib
# author: Patrick Ettenhuber (pettenhuber@gmail.com)
# date: January, 2016

# Import stuff
import os
from shutil import copyfile, move

def update_old_tensor_type(ofile,slins,ilin):
   j     = ilin + 1
   line  = slins[ilin]
   Found = False

   pattern1 = "firstline="
   pattern2 = "lastline="

   while not Found:

      line = slins[j]
      Found = pattern1 in line and pattern2 in line

      if( not Found ):
         ofile.write(line)
         j+=1

   fl_b = line.find(pattern1) + len(pattern1)
   fl_e = line.find(",",fl_b)
   if fl_e == -1 :
      fl_e = line.find("]",fl_b)
   ll_b = line.find(pattern2) + len(pattern2)
   ll_e = line.find(",",ll_b)
   if ll_e == -1 :
      ll_e = line.find("]",ll_b)

   if ll_b < fl_b:
      print "ERROR: please make sure that lastline= occurs after firstline= in line "+str(j)

   # search the tensor_type_def for the correct line numbers
   ttf = open("../src/tensor_type_def.F90",'r')
   f_line = 0
   t_line = 0
   for tt_iline, tt_line in enumerate(ttf):
      if "end type tensor" == tt_line.strip():
         t_line = tt_iline
      elif "type :: tensor" == tt_line.strip():
         f_line = tt_iline

   # build the new line with the updated numbers
   line = line[:fl_b] + str(f_line+1) + line[fl_e:ll_b] + str(t_line+1) + line[ll_e:]

   #write the line
   ofile.write(line)

   # return the new counter
   return j 


#Get all precompiler flags used in F90 files of ScaTeLib
precompiler_set = []
cmake_opts_set  = []
data_           = [] 
docfound        = True
whitelist       = ["../cmake","../src","../doc","../testing"]
for root, dirs, files in os.walk("../",topdown=True):

   # Modify the directories such that only paths in whitelist are followed (no build paths in <root>)
   dirs[:] = [ d for d in dirs for w in whitelist if os.path.join(root,d).startswith(w) ]

   for fi in files:            

      # gather info from fortran files
      if fi.endswith(".F90"):
         fpath = os.path.join(root, fi)
         f = open(fpath,'r')
         fl = f.readlines()
         f.close()

         for iline,line in enumerate(fl):
            line = line.upper().strip()
            if line.startswith("SUBROUTINE") or line.startswith("FUNCTION") or line.startswith("INTERFACE"):
               jline = iline - 1
               while fl[jline].upper().strip().startswith("!"):
                  jline += -1
               if( jline == iline -1 ):
                  print "WARNING: no documentation found for "+fl[iline].strip()[0:line.find("(")]+" in ",os.path.join(root,fi)," +"+str(iline)+""
                  docfound = False
                  exit()

         
            if line.startswith("#IFDEF"):
               precompiler_set.append(line.strip().split()[1].upper())

      # gather info from cmake files
      if fi.endswith(".cmake") or fi == "CMakeLists.txt" :
         fpath = os.path.join(root, fi)
         f = open(fpath,'r')
         for line in f:
            if line.upper().strip().startswith("OPTION("):
               cmake_opts_set.append(line.upper().strip().replace("OPTION(","").split()[0])

precompiler_set = set(precompiler_set)
cmake_opts_set  = set(cmake_opts_set)


# read the lines of the file
ifile = open("doc.tex",'r')
slins = ifile.readlines()
ifile.close()

# define output file
ofile = open("doc_work.tex",'w')

# get the set of documented precompiler variables
doc_precomp = []
doc_cmakeop = []

# search the source document doc.tex for "%UPDATE_" and a keyword, then update the lslisting afterwards
ilin = 0
while ilin < len(slins):

   #get the line
   line = slins[ilin]

   # if an update is found, perform the update and write the result, also increment ilin respectively
   if "%UPDATE_" in line:
      second_part =line[8:].strip()

      if(second_part == "OLD_TENSOR_TYPE"):
         ilin = update_old_tensor_type(ofile,slins,ilin)
      else:
         print "Update command not found: "+second_part+" of line: "+str(ilin)
         exit()

   # if an update is found, perform the update and write the result, also increment ilin respectively
   elif "\PCFlag{" in line:
      b_var = line.find("\PCFlag{")+len("\PCFlag{")
      e_var = line.find("}",b_var)
      if( e_var == -1 ):
         print "ERROR \PCFlag{: parenthesis not closed in line "+str(ilin)
         exit(-1)
      doc_precomp.append( line[ b_var : e_var ] )
      ofile.write(line)

   # if an update is found, perform the update and write the result, also increment ilin respectively
   elif "\cmakeoption{" in line:
      b_var = line.find("\cmakeoption{")+len("\cmakeoption{")
      e_var = line.find("}",b_var)
      if( e_var == -1 ):
         print "ERROR cmakeoption: parenthesis not closed in line "+str(ilin)
         exit(-1)
      doc_cmakeop.append( line[ b_var : e_var ] )
      ofile.write(line)

   # nothing do do, just write the unmodified line
   else:
      ofile.write(line)

   # update the counter
   ilin += 1


# Sanity checks
ok = docfound
for defd in doc_precomp:
   if defd not in precompiler_set:
      ok = False
      print "ERROR: precompiler var "+defd+" is documented but not used"
      exit(-1)
for defd in precompiler_set:
   if defd not in doc_precomp:
      ok = False
      print defd
      print "ERROR: precompiler var "+defd+" is used but not documented"
      exit(-1)
for defd in doc_cmakeop:
   if defd not in cmake_opts_set:
      ok = False
      print "ERROR: cmake option "+defd+" is documented but not used"
      exit(-1)
for defd in cmake_opts_set:
   if defd not in doc_cmakeop:
      ok = False
      print defd
      print "ERROR: cmake option "+defd+" is used but not documented"
      exit(-1)

if( ok ):
   # normal termination
   move("doc_work.tex","doc.tex")
   exit(0)
else:
   # errors before termination
   print "ERRORS detected"
   exit(-1)
