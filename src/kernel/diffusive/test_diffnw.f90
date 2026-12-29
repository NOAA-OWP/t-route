program repeat_diffnw
  use diffusive, only: diffnw
  implicit none
  integer, parameter :: nt=13
  integer :: net(2,15), sizes(4,2), gauges(2), run
  double precision :: times(10), params(11), bed(4,2), unit(4,2), dx(4,2)
  double precision :: lat(1,4,2), bc(nt,2), tail(nt), empty(0,4,2), cross(0,0)
  double precision :: q(nt,4,2), elev(nt,4,2), depth(nt,4,2), outlet(nt,8)

  times=[300d0,0d0,1d0,300d0,3600d0,300d0,300d0,300d0,300d0,10d0]
  params=[.95d0,.5d0,10d0,1d4,-15d0,-10d0,1d0,.02831d0,.0001d0,1d0,2d0]
  net=0
  net(1,1:4)=[4,2,0,555]
  net(2,1:5)=[3,-99,1,1,555]
  bed(:,1)=[5d0,4d0,3d0,2d0]
  bed(:,2)=[2d0,1d0,0d0,0d0]
  unit=1d0
  dx=1000d0
  lat=.0001d0
  bc=0d0
  tail=1d0
  gauges=0
  sizes=0
  do run=1,8
    call diffnw(times,1,nt,nt,nt,nt,nt,4,2,bed,6*unit,unit,8*unit,24*unit,.04d0*unit, &
      .08d0*unit,.001d0*unit,dx,4*unit,15,net,lat,bc,tail,bc,11,params,0,empty,empty,empty, &
      sizes,bc,gauges,dx,0,0,cross,bed,q,elev,depth)
    outlet(:,run)=q(:,3,2)
    print '(i3,2f18.9)', run,depth(1,1,1),outlet(nt,run)
  end do
  do run=2,8
    if (any(outlet(:,run)/=outlet(:,1))) error stop 1
  end do
end program
