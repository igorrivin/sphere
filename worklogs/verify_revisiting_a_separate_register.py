"""Give a retired sheet a true receiver port at its first source, then write to it again."""

from verify_mixed_cyclic_guard import sheet
from verify_retired_register_return import detour
from verify_separate_socket_registers import install_receiver, prepare_registers
from verify_transverse_socket_edge import corner, rail_flags, write_edge
from verify_two_writes_in_a_cyclic_receiver import require


def verify():
    host = prepare_registers([3, 1, 1, 1], [(1, 0), (2, 0), (3, 0)])
    first_source = host.guards[0][1]
    second_source = host.guards[0][0][::-1]
    mesh, legs = detour(host, (0, 1), (2, 0))
    tri = mesh.tri
    old_size = tri.size()
    port, rows = install_receiver(tri, first_source[1], sheet(1, 2), mirrored=True)
    print_cell, ends = write_edge(tri, second_source, port, rows)
    latest = {tri.tetrahedron(print_cell).vertex(j).index() for j in ends}
    old_legs = [{tri.tetrahedron(c).vertex(j).index() for j in pair} for c, pair in legs]
    new_source = corner(tri, (second_source[1], 3))
    old_source = corner(tri, (first_source[1], 3))
    require(latest == {old_source, new_source} and old_source in old_legs[0] ^ old_legs[1],
            'Second true edge reaches the first true print')
    require(new_source in {corner(tri, flag) for flag in rail_flags(tri, host.rails[0])},
            'New source has a direct true incidence on the main numerical rail')
    c, shoulder, foot = host.spokes[0, 1]
    require(corner(tri, (c, shoulder)) == old_source and corner(tri, (c, foot)) == corner(tri, host.slots[0][1]),
            'Original spoke names the other end on the main numerical rail')
    require(tri.size() - old_size == 905, 'Price of opening the port and revisiting it')
    require(tri.isValid() and tri.isClosed() and tri.isOrientable() and tri.isConnected(),
            'Closed final chart')
    print(f'{tri.size()} tetrahedra. The revisit joins two main-clock positions and costs 905 tetrahedra.')


if __name__ == '__main__':
    verify()
