# This file is part of crest.
# SPDX-Identifier: LGPL-3.0-or-later
#
# crest is free software: you can redistribute it and/or modify it under
# the terms of the GNU Lesser General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# crest is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU Lesser General Public License for more details.
#
# You should have received a copy of the GNU Lesser General Public License
# along with crest.  If not, see <https://www.gnu.org/licenses/>.

set(dir "${CMAKE_CURRENT_SOURCE_DIR}")

list(APPEND srcs
  "${dir}/parameters.f90"
  "${dir}/io.f90"
  "${dir}/type_components.f90" 
  "${dir}/type_ensemble.f90"
  "${dir}/type.f90"
  "${dir}/strucreader.f90"
  "${dir}/sdfio.f90"
  "${dir}/intcoords.f90"
)

set(srcs ${srcs} PARENT_SCOPE)






