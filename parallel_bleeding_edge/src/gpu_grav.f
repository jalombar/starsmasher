      subroutine set_nusegpus
      implicit none
      integer nintvar,neos,nusegpus,nselfgravity,ncooling,nkernel
      common/integration/nintvar,neos,nusegpus,nselfgravity,ncooling,
     $     nkernel
      nusegpus=1
      nselfgravity=1
      return
      end

      subroutine get_gpu_count(actual_gpu_count,myrank_in)
      implicit none
      integer actual_gpu_count,myrank_in,ios,nvis
      character*20 gpucfilename
      character*80 command

      actual_gpu_count=0
      write(gpucfilename,'(A,I4.4)')'temp_gpu_count_',myrank_in
      command='nvidia-smi -L 2>/dev/null | wc -l > '
     $     //trim(gpucfilename)
      call system(trim(command))
      open(unit=400+myrank_in,file=gpucfilename,status='old',
     $     action='read',iostat=ios)
      if(ios.eq.0) then
         read(400+myrank_in,*,iostat=ios)actual_gpu_count
         close(400+myrank_in)
         call system('rm -f '//trim(gpucfilename))
      endif
      if(ios.ne.0) actual_gpu_count=0
c     nvidia-smi lists every GPU of the node, and CUDA_VISIBLE_DEVICES may
c     leave this process only some of them
      call visible_gpus(nvis)
      if(nvis.eq.0) then
         actual_gpu_count=0
      elseif(nvis.gt.0) then
         if(actual_gpu_count.eq.0) actual_gpu_count=nvis
         actual_gpu_count=min(actual_gpu_count,nvis)
      endif
      return
      end

c     the number of GPUs in CUDA_VISIBLE_DEVICES, -1 if it is not set.  As
c     CUDA does, the list ends at the first entry that is not a GPU
      subroutine visible_gpus(nvis)
      implicit none
      integer nvis,st,l,i,j
      character*2048 val
      character*4 e
      nvis=-1
      call get_environment_variable('CUDA_VISIBLE_DEVICES',val,l,st)
      if(st.ne.0) return
      nvis=0
      i=1
      do while(i.le.l)
         j=index(val(i:l),',')
         if(j.eq.0) j=l-i+2
         e=adjustl(val(i:i+j-2))
         if(verify(e(1:1),'0123456789').ne.0 .and. e.ne.'GPU-' .and.
     $        e.ne.'MIG-') return
         nvis=nvis+1
         i=i+j
      enddo
      return
      end

      subroutine get_gravity_using_cpus
      return
      end
