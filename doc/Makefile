
depend_list=doc.tex \
	    bib.bib \
	    update_doc.py \
	    ../src/*.F90

doc.pdf: $(depend_list)
	python update_doc.py
	pdflatex doc
	bibtex doc
	pdflatex doc
	pdflatex doc
clean:
	rm -rf *.bbl *.aux *.toc *.out *.log
