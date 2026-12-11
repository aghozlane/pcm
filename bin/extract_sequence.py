#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#    This program is free software: you can redistribute it and/or modify
#    it under the terms of the GNU General Public License as published by
#    the Free Software Foundation, either version 3 of the License, or
#    (at your option) any later version.
#    This program is distributed in the hope that it will be useful,
#    but WITHOUT ANY WARRANTY; without even the implied warranty of
#    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#    GNU General Public License for more details.
#    A copy of the GNU General Public License is available at
#    http://www.gnu.org/licenses/gpl-3.0.html

"""Extract fasta sequence from multifasta."""

import sys
import os


def extract_data(output_dir, input_file):
    """Write each sequence of input_file in output_dir/<header>.fasta"""
    output = None
    try:
        with open(input_file, "rt") as input_fasta:
            for line in input_fasta:
                if line[0] == ">":
                    # Close old file
                    if output:
                        output.close()
                    # Open new file
                    output = open(output_dir + os.sep + line[1:].strip()
                                  + ".fasta", "wt")
                    output.write(line)
                elif output and len(line.strip()) > 0:
                    output.write(line)
    except IOError:
        sys.exit("Error cannot open")
    finally:
        if output:
            output.close()


#==============================================================
# Main program
#==============================================================
def main():
    """
    Main program function
    """
    if len(sys.argv) != 3:
        sys.exit("Error, the program take two arguments : ./{0} file.fasta "
                 "output_dir".format(sys.argv[0]))
    output_dir = sys.argv[2] + os.sep
    print(output_dir)
    os.makedirs(output_dir, exist_ok=True)
    extract_data(output_dir, sys.argv[1])


if __name__ == '__main__':
    main()
