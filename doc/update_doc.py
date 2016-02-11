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

def update_subfuncint(ofile,slins,ilin,nlist):
   line  = slins[ilin]
   Found = False

   #second argument is the description which needs to be extracted
   description_b = line.find("{",line.find("{")+1) + 1
   description_e = line.find("}",description_b )
   description   = line[description_b:description_e]

   # build the new line with the updated numbers
   line = "\subfuncint{"+nlist[0]+"}{"+description+"}{"+str(nlist[1])+"}{"+str(nlist[2])+"}{"+nlist[3]+"}\n"

   #write the line
   ofile.write(line)

   # return the new counter
   return ilin

def update_interfacedto(ofile,slins,ilin,nlist):
   line  = slins[ilin]
   Found = False

   # build the new line with the updated numbers
   line = "\interfacedto{"+nlist[0]+"}{generated}{"+str(nlist[1])+"}{"+str(nlist[2])+"}{"+nlist[3]+"}\n"

   #write the line
   ofile.write(line)

   # return the new counter
   return ilin


#Find things to document in ScaTeLib
precompiler_set = [] #Get all precompiler flags used in F90 files of ScaTeLib
cmake_opts_set  = [] #Get all Cmake Options used in ScaTeLib
paramco_set     = [] #Get all parameters and counters used in ScaTeLib
funcdoc_data    = [] #Get all documentation of subroutines, functions and interfaces
docfound        = True

#Only include files from the src dir for finding subroutines
whitelist       = ["../src"]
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
            uline = line.upper().strip()
            line  = line.strip()

            if uline.startswith("SUBROUTINE") or uline.startswith("PURE SUBROUTINE") or ((uline.startswith("FUNCTION") or uline.startswith("PURE") or uline.startswith("INTEGER") or uline.startswith("CHARACTER") or uline.startswith("REAL") or uline.startswith("LOGICAL")) and "FUNCTION" in uline) or uline.startswith("INTERFACE"):

               # If !INTERFACE is found, it is indicated that the function is documented under a different suroutine
               doc_with_other = True

               jline = iline - 1
               # Find the lines before the defininition of a subroutine which should be included in the doc, i.e. all commented lines
               while fl[jline].upper().strip().startswith("!"):
                  jline += -1
                  if fl[jline].upper().strip().startswith("!INTERFACED") :
                     doc_with_other = True
               jline += 1
               # Find the lines following the defininition of a subroutine which should be included in the doc, i.e. all lines beginning with &
               kline = iline + 1
               while fl[jline].upper().strip().startswith("&"):
                  kline += 1
               kline += -1

               if uline.startswith("SUBROUTINE"):
                  b_name = uline.find("SUBROUTINE") + len("SUBROUTINE")
                  e_name = uline.find("(",b_name)
               elif uline.startswith("PURE SUBROUTINE"):
                  b_name = uline.find("PURE SUBROUTINE") + len("PURE SUBROUTINE")
                  e_name = uline.find("(",b_name)
               elif "PURE FUNCTION" in uline and "(" in uline :
                  b_name = uline.find("PURE FUNCTION") + len("PURE FUNCTION")
                  e_name = uline.find("(",b_name)
               elif "FUNCTION" in uline and "(" in uline :
                  b_name = uline.find("FUNCTION") + len("FUNCTION")
                  e_name = uline.find("(",b_name)
               elif uline.startswith("INTERFACE"):
                  b_name = uline.find("INTERFACE") + len("INTERFACE") 
                  b_name = b_name + len(uline[b_name]) - len(uline[b_name].strip())
                  e_name = uline.find(" ",b_name)

               # if the routine/interface has no arguments
               if e_name == -1 :
                  e_name = len(uline)

               # use the original case of the definition when storing the function
               func_name = line[ b_name:e_name ].strip()

               #check if there is documentation available
               if( jline == iline ):
                  print "WARNING: no documentation found for "+func_name+" in ",os.path.join(root,fi)," +"+str(iline)
                  docfound = False

               # there should be no & between the function name and the argument list !!
               if "&" in func_name:
                  print "ERROR: uline breaks are not yet supported in the function definition in ",os.path.join(root,fi)," +"+str(iline)+""
                  exit(-1)

               # store the data for the function and use it in the tex file
               # replace the ../ by nothing because of the latex funtion used does not do a replacement
               funcdoc_data.append([func_name,jline+1,kline+1,os.path.join(root,fi).replace("../","")])


# Include all dirs for precompiler flags and options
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
            uline = line.upper().strip()
            line  = line.strip()
            # find all used precompiler flags
            if uline.startswith("#IFDEF"):
               precompiler_set.append(uline.strip().split()[1].upper())
      # gather info from cmake files
      if fi.endswith(".cmake") or fi == "CMakeLists.txt" :
         fpath = os.path.join(root, fi)
         f = open(fpath,'r')
         for line in f:
            if line.upper().strip().startswith("OPTION("):
               cmake_opts_set.append(line.upper().strip().replace("OPTION(","").split()[0])

precompiler_set = set(precompiler_set)
cmake_opts_set  = set(cmake_opts_set)
paramco_set     = set(paramco_set)


# read the lines of the file
ifile = open("doc.tex",'r')
slins = ifile.readlines()
ifile.close()

# define output file
ofile = open("doc_work.tex",'w')

# get the set of documented precompiler variables
doc_precomp = []
doc_cmakeop = []
doc_paramco = []

# search the source document doc.tex for "%UPDATE_" and a keyword, then update the lslisting afterwards
ilin = 0
while ilin < len(slins):

   #get the line
   line = slins[ilin]

   # if an update is found, perform the update and write the result, also increment ilin respectively
   if "%UPDATE_" in line:


      #analyze
      second_part =line[8:].strip()

      if(second_part == "OLD_TENSOR_TYPE"):
         #write the functional comment
         ofile.write(line)
         ilin = update_old_tensor_type(ofile,slins,ilin)
      elif(second_part == "MISSING_FUNCTIONS"):
         # build the new line with the updated numbers
         for ilist, nlist in enumerate(funcdoc_data):
            extra_line = "\interfacedto{"+nlist[0]+"}{generated}{"+str(nlist[1])+"}{"+str(nlist[2])+"}{"+nlist[3]+"}\n"
            ofile.write(extra_line)

         del funcdoc_data
         #write the functional comment
         ofile.write(line)
      else:
         print "Update command not found: "+second_part+" of line: "+str(ilin)
         exit()

   # check precompiler flags
   elif "\PCFlag{" in line:
      b_var = line.find("\PCFlag{")+len("\PCFlag{")
      e_var = line.find("}",b_var)
      if( e_var == -1 ):
         print "ERROR \PCFlag{: parenthesis not closed in line "+str(ilin)
         exit(-1)
      doc_precomp.append( line[ b_var : e_var ] )
      ofile.write(line)

   # check cmake options
   elif "\cmakeoption{" in line:
      b_var = line.find("\cmakeoption{")+len("\cmakeoption{")
      e_var = line.find("}",b_var)
      if( e_var == -1 ):
         print "ERROR cmakeoption: parenthesis not closed in line "+str(ilin)
         exit(-1)
      doc_cmakeop.append( line[ b_var : e_var ] )
      ofile.write(line)

   # check public parameters and counters
   elif "\paramcounter{" in line:
      b_var = line.find("\paramcounter{")+len("\paramcounter{")
      e_var = line.find("}",b_var)
      if( e_var == -1 ):
         print "ERROR cmakeoption: parenthesis not closed in line "+str(ilin)
         exit(-1)
      doc_paramco.append( line[ b_var : e_var ] )
      ofile.write(line)

   # check whether a function has been documented in the doc.tex
   elif "\subfuncint{" in line:
      b_var = line.find("\subfuncint{")+len("\subfuncint{")
      e_var = line.find("}",b_var)
      if( e_var == -1 ):
         print "ERROR cmakeoption: parenthesis not closed in line "+str(ilin)
         exit(-1)
      found_and_updated = False

      for ilist, nlist in enumerate(funcdoc_data):
         if line[ b_var : e_var ] == nlist[0] :
            ilin = update_subfuncint(ofile,slins,ilin,nlist)
            del funcdoc_data[ilist]
            found_and_updated = True
            break

   # check whether a function has been documented in the doc.tex
   elif "\interfacedto{" in line:
      b_var = line.find("\interfacedto{")+len("\interfacedto{")
      e_var = line.find("}",b_var)
      if( e_var == -1 ):
         print "ERROR cmakeoption: parenthesis not closed in line "+str(ilin)
         exit(-1)
      found_and_updated = False

      for ilist, nlist in enumerate(funcdoc_data):
         if line[ b_var : e_var ] == nlist[0] :
            ilin = update_interfacedto(ofile,slins,ilin,nlist)
            del funcdoc_data[ilist]
            found_and_updated = True
            break

      if not found_and_updated:
         print "ERROR: could not find function, subroutine or interface ",line[ b_var : e_var ]," in any .F90 file"
         exit(-1)

   # nothing do do, just write the unmodified line
   else:
      ofile.write(line)

   # update the counter
   ilin += 1

warn = docfound
if warn :
   print "WARNINGS DETECTED!!!"

# Sanity checks
ok = True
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

#for nlist in funcdoc_data:
#   print "ERROR: function "+nlist[0]+" is not referred to in doc.tex"

if( ok ):
   # normal termination
   move("doc_work.tex","doc.tex")
   exit(0)
else:
   # errors before termination
   print "ERRORS detected"
   exit(-1)
