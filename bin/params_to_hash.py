#!/usr/bin/env python3

import fire


def params_list_str_to_rows(params_list_str: str) -> list[tuple[str, str]]:
    """Parse the stringified Groovy list of `[parameters_combination, hash]` pairs.

    Input example (commas inside a combination are already replaced with semicolons):
    "[[[[patchsize; 10]]/[[method; pca]], 3f2a...], [[[[patchsize; 20]]/[[method; pca]], 9b1c...]]"

    Returns a list of `(hash, parameters)` tuples.
    """
    # TODO: make this versatile and not hardcoded
    params_list_str = str(params_list_str).strip('[ ]')  # remove leading and trailing brackets
    params_list = params_list_str.split(',')

    if len(params_list) % 2 != 0:
        raise ValueError('Expected an even number of comma separated items '
                         '(parameters combination, hash).')

    rows = []
    for i in range(0, len(params_list), 2):
        # add exactly 2 opening and closing brackets for complete list syntax after stripping
        param_string = '[[' + params_list[i].strip('[ ]') + ']]'
        # remove bracket leftovers enclosing hash values
        param_hash = params_list[i + 1].strip('[ ]')
        rows.append((param_hash, param_string))
    return rows


def main(params_list_str: str,
         savefile: str = 'hash_to_combination.tsv') -> None:
    rows = params_list_str_to_rows(params_list_str)

    with open(savefile, 'w') as f:
        f.write('hash\tparameters\n')
        f.writelines(f'{param_hash}\t{param_string}\n' for param_hash, param_string in rows)


if __name__ == '__main__':
    fire.Fire(main)
