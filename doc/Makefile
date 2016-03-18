
depend_list=doc.tex \
	    bib.bib \
	    OCDscript.py \
	    ../src/*.F90 \
	    ../src/autogen/*.F90

doc.pdf: $(depend_list)
	python OCDscript.py
	pdflatex doc
	bibtex doc
	pdflatex doc
	pdflatex doc
clean:
	rm -rf *.bbl *.aux *.toc *.out *.log
