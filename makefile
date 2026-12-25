objects=$(OBJDIR)/adjacency_eig.o \
        $(OBJDIR)/adjacency_matrix.o \
        $(OBJDIR)/altcyc_in_pm.o \
        $(OBJDIR)/balavenu1995.o \
        $(OBJDIR)/bipartition_check.o \
        $(OBJDIR)/cellneigh.o \
        $(OBJDIR)/chemical_graph_info.o \
        $(OBJDIR)/clique_bron_kerbosch.o \
        $(OBJDIR)/clique_bron_kerbosch2.o \
        $(OBJDIR)/connected_components.o \
        $(OBJDIR)/cyclebasis_in_pm.o \
        $(OBJDIR)/cycle_finder.o \
        $(OBJDIR)/cycle_finder0.o \
        $(OBJDIR)/cycle_finder1.o \
        $(OBJDIR)/cycle_finder2.o \
        $(OBJDIR)/cycle_finder3.o \
        $(OBJDIR)/cycle_finder4.o \
        $(OBJDIR)/cycle_finder_n.o \
        $(OBJDIR)/cycles_adjacency.o \
        $(OBJDIR)/files_dealing_cycle.o \
        $(OBJDIR)/files_dealing_match.o \
        $(OBJDIR)/gaussian_mod2_delete_repeated_eqs.o \
        $(OBJDIR)/gaussian_mod2_delete_zero_eqs.o \
        $(OBJDIR)/gaussian_mod2_elimination.o \
        $(OBJDIR)/gaussian_mod2_remaining.o \
        $(OBJDIR)/int_to_char.o \
        $(OBJDIR)/make_cycles_matrix.o \
        $(OBJDIR)/make_pm_cycles_matrix.o \
        $(OBJDIR)/max_sextets_in_pm.o \
        $(OBJDIR)/mns2pme_files.o \
        $(OBJDIR)/neighbors_adj.o \
        $(OBJDIR)/neighbors_adj2.o \
        $(OBJDIR)/neighbors_r_nn.o \
        $(OBJDIR)/neighbors_r_neigh.o \
        $(OBJDIR)/neighbors_r_neigh2.o \
        $(OBJDIR)/pdf_maker_match.o \
        $(OBJDIR)/pme2mns.o \
        $(OBJDIR)/pme2mns_files.o \
        $(OBJDIR)/reading_cycles.o \
        $(OBJDIR)/reading_cycles_per_pm.o \
        $(OBJDIR)/reading_lig.o \
        $(OBJDIR)/reading_n.o \
        $(OBJDIR)/reading_xyz.o \
        $(OBJDIR)/reso_gt_works.o \
        $(OBJDIR)/scycles_read_tarjan.o \
        $(OBJDIR)/svg2pdf_match.o \
        $(OBJDIR)/svg2pdf_cycle.o \
        $(OBJDIR)/svg_maker_cycle.o \
        $(OBJDIR)/svg_maker_match.o \
        $(OBJDIR)/svg_pdf_cycle.o \
        $(OBJDIR)/svg_pdf_match.o \
        $(OBJDIR)/viewbox_check.o \
        $(OBJDIR)/tally_counter.o
SRCDIR=Src
OBJDIR=Obj
ML=ar
MLFLAG=r 
FC=gfortran
FFLAGS  = -fbounds-check -fcheck=all -Wall -g -pg -Wmaybe-uninitialized
FFLAGS2  = 
giraolib: $(objects)
	$(ML) ${MLFLAG} gt_lib.a $(objects)
$(OBJDIR)/%.o: $(SRCDIR)/%.f90
	$(FC) $(FFLAGS)  -O2 -J $(OBJDIR) -c -o $@ $< 
clean:
	rm gt_lib.a $(objects)

