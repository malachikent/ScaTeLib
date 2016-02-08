
depend_list=doc.tex \
	    bib.bib \
	    update_doc.py \
	    ../src/tensor_type_def.F90

doc.pdf: $(depend_list)
	python update_doc.py
	pdflatex doc
	bibtex doc
	pdflatex doc
	pdflatex doc
clean:
	rm -rf *.bbl *.aux *.toc *.out *.log
