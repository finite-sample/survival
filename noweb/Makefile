# Historical algorithm notes only. Package sources live in R/ and src/.
PARTS = main.Rnw \
	exact.nw \
	agreg.Rnw \
	coxsurv.Rnw \
	finegray.Rnw \
	predict.coxph.Rnw \
	survexp.Rnw \
	pyears.Rnw pyears2.Rnw \
	residuals.survfit.Rnw \
	residuals.survfit2.Rnw \
	residuals.survreg.Rnw \
	survfit.Rnw \
	msurv.nw \
	statefig.Rnw\
	yates.Rnw  yates2.Rnw\
	tail

.PHONY: all doc clean
all: doc

doc: code.pdf 

code.pdf: code.tex noweb.sty
	pdflatex code.tex
	pdflatex code.tex

code.nw: $(PARTS)
	cat $(PARTS) > code.nw

code.tex: code.nw
	echo "library(noweb); noweave('code.nw')" | R  --slave

clean:
	-rm -f code.nw code.log code.aux code.toc code.tex code.bbl code.blg code.out
	-rm -f noweb.sty

noweb.sty:
	echo 'library(noweb); data(noweb); cat(noweb.sty, sep="\n", file="noweb.sty")' |  R  --slave
