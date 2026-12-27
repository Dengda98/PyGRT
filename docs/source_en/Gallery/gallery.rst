Gallery
===========

This gallery shows examples of calculations with **PyGRT**. Plots use |Matplotlib| or |GMT|.
Computations use the **PyGRT** Python interface or the :command:`grt` executable.
All examples are available under `docs/source/Gallery <https://github.com/Dengda98/PyGRT/tree/main/docs/source/Gallery>`_
on the project page.

.. jinja::

    {% macro card(idx) %}
    .. grid-item-card:: :doc:`ex{{ idx }}/ex{{ idx }}`
        :class-item: cropped-grid
        :padding: 1
        :link-type: doc
        :link: ex{{ idx }}/ex{{ idx }}

        .. figure:: ex{{ idx }}/cover.*
    {% endmacro %}
    
    .. raw:: html

        <strong style="font-size: 1.5em;">Dynamic full-wave solutions</strong>
        <br><br>

    .. grid:: 1 1 2 3

        {{ card('01')  | indent(8, first=true) }}  

        {{ card('02')  | indent(8, first=true) }}

        {{ card('03')  | indent(8, first=true) }}

        {{ card('04')  | indent(8, first=true) }}

        {{ card('05')  | indent(8, first=true) }}

        {{ card('06')  | indent(8, first=true) }}

        {{ card('07')  | indent(8, first=true) }}

        {{ card('08')  | indent(8, first=true) }}

        {{ card('09')  | indent(8, first=true) }}

        {{ card('10')  | indent(8, first=true) }}
        
        {# {{ card('11')  | indent(8, first=true) }} #}

        {{ card('14')  | indent(8, first=true) }}

        {{ card('16')  | indent(8, first=true) }}

        {{ card('17')  | indent(8, first=true) }}

        {{ card('20')  | indent(8, first=true) }}

        {{ card('21')  | indent(8, first=true) }}

        {{ card('22')  | indent(8, first=true) }}

        {{ card('23')  | indent(8, first=true) }}

        {{ card('24')  | indent(8, first=true) }}

    .. raw:: html

        <strong style="font-size: 1.5em;">Dynamic surface-wave solutions</strong>
        <br><br>

    .. grid:: 1 1 2 3

        {{ card('07')  | indent(8, first=true) }}

        {{ card('25')  | indent(8, first=true) }}

        {{ card('26')  | indent(8, first=true) }}

        {{ card('27')  | indent(8, first=true) }}

    .. raw:: html

        <strong style="font-size: 1.5em;">Static solutions</strong>
        <br><br>

    .. grid:: 1 1 2 3

        {{ card('12')  | indent(8, first=true) }}

        {{ card('13')  | indent(8, first=true) }}

        {{ card('15')  | indent(8, first=true) }}

        {{ card('18')  | indent(8, first=true) }}

        {{ card('19')  | indent(8, first=true) }}



.. toctree::
   :hidden:
   :glob:

   ex*/ex*
