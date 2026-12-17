


var telefluSelectedRefIds = [];

$(document).ready(function () {

  $('#teleflu_create-button').click(function () {

      var url = $('#teleflu_create-button').attr('maps-url');
      var csrf = $('#teleflu_create-button').attr('csrf');

      var checkedRows_refs = [];
      $('.teleflu_reference-checkbox:checked').each(function() {
        var ref_id = $(this).attr('ref_id');
        checkedRows_refs.push(ref_id);
      });

      if (telefluSelectedRefIds.length > 0) {
        var ordered_refs = telefluSelectedRefIds.filter(function(ref_id) {
          return checkedRows_refs.indexOf(ref_id) !== -1;
        });
        checkedRows_refs.forEach(function(ref_id) {
          if (ordered_refs.indexOf(ref_id) === -1) {
            ordered_refs.push(ref_id);
          }
        });
        checkedRows_refs = ordered_refs;
      }

      if (checkedRows_refs.length == 0){
        $('#id_messages_remove').append('<div class="alert alert-dismissible alert-warning">' +
        'No references were selected.' +
        '<button type="button" class="close" data-dismiss="alert" aria-hidden="true">&times;</button>' +
        '</div>');
        return;
      }

      telefluSelectedRefIds = checkedRows_refs.slice();

      $.ajax({
        type: 'POST',
        url: url,
        data: {
          'csrfmiddlewaretoken': csrf,
          'ref_ids': checkedRows_refs,
        },
        success: function (data) {
          if (data['is_ok']) {
            $('#teleflu_reference_description').val(data['default_description'] || '');
            $('#teleflu_reference_maps_table_div').html(data['my_content']);
            $('#teleflu_map_select_all').prop('checked', false);
            $('#teleflu_ref_modal').one('hidden.bs.modal', function () {
              $('#teleflu_reference_maps_modal').modal('show');
            }).modal('hide');
          } else if (data['is_error']) {
            $('#id_messages_remove').append('<div class="alert alert-dismissible alert-warning">' +
              'The reference maps could not be loaded.' +
              '<button type="button" class="close" data-dismiss="alert" aria-hidden="true">&times;</button>' +
              '</div>');
          } else if (data['is_empty']) {
            $('#id_messages_remove').append('<div class="alert alert-dismissible alert-warning">' +
              'No reference map files are available for the selected references.' +
              '<button type="button" class="close" data-dismiss="alert" aria-hidden="true">&times;</button>' +
              '</div>');
          }
        }
      });

    });

  $('#teleflu_merge_create-button').click(function () {

      var url = $('#teleflu_merge_create-button').attr('href');
      var csrf = $('#teleflu_merge_create-button').attr('csrf');

      var selected_map_ids = [];
      $('.teleflu-reference-map-checkbox:checked').each(function() {
        selected_map_ids.push($(this).attr('map_id'));
      });

      if (telefluSelectedRefIds.length == 0){
        $('#id_messages_remove').append('<div class="alert alert-dismissible alert-warning">' +
        'No references were selected.' +
        '<button type="button" class="close" data-dismiss="alert" aria-hidden="true">&times;</button>' +
        '</div>');
        return;
      }

      if (selected_map_ids.length == 0){
        $('#id_messages_remove').append('<div class="alert alert-dismissible alert-warning">' +
        'No reference maps were selected.' +
        '<button type="button" class="close" data-dismiss="alert" aria-hidden="true">&times;</button>' +
        '</div>');
        return;
      }

      var checkedRows_samples = JSON.parse(sessionStorage.getItem('checkedRows')) || [];
      var remember = document.getElementById('checkBoxAll');

      $.ajax({
        type: 'POST',
        url: url,
        data: {
          'csrfmiddlewaretoken': csrf,
          'ref_ids': telefluSelectedRefIds,
          'reference_map_ids': selected_map_ids,
          'reference_description': $('#teleflu_reference_description').val(),
          'sample_ids': checkedRows_samples,
          'check_box_all': remember ? remember.checked : false,
        },
        success: function (data) {
          if (data['is_ok'] && !data['exists']) {
            $('#id_messages_remove').append('<div class="alert alert-dismissible alert-success">' +
              'References successfully added' +
              '<button type="button" class="close" data-dismiss="alert" aria-hidden="true">&times;</button>' +
              '</div>');
              $('#teleflu_reference_table_div').html(data.empty_content);
              $('#teleflu_search-input').val('');
              $('.teleflu_reference-checkbox').prop('checked', false);
              $('.teleflu-reference-map-checkbox').prop('checked', false);
              telefluSelectedRefIds = [];
              $('#teleflu_reference_maps_modal').modal('hide');
              teleflu_projects_load();

          } else if (data['is_error']) {
            $('#id_messages_remove').append('<div class="alert alert-dismissible alert-warning">' +
              'The references were not added.' +
              '<button type="button" class="close" data-dismiss="alert" aria-hidden="true">&times;</button>' +
              '</div>');
              $('#teleflu_reference_maps_modal').modal('hide');

          } else if (data['is_empty']) {
            $('#id_messages_remove').append('<div class="alert alert-dismissible alert-warning">' +
              'No references or reference maps were selected.' +
              '<button type="button" class="close" data-dismiss="alert" aria-hidden="true">&times;</button>' +
              '</div>');

          } else if (data['exists']) {
            $('#id_messages_remove').append('<div class="alert alert-dismissible alert-warning">' +
              'A Project with these references already exists.' +
              '<button type="button" class="close" data-dismiss="alert" aria-hidden="true">&times;</button>' +
              '</div>');
              $('#teleflu_reference_maps_modal').modal('hide');
          }
        }
      });

    });

  $(document).on('change', '#teleflu_map_select_all', function () {
    $('.teleflu-reference-map-checkbox').prop('checked', this.checked);
  });
});

$(document).ready(function(){

  var elements = document.getElementsByName("teleflu_select_ref");

  for(var i = 0, n = elements.length; i < n; i++){
    elements[i].addEventListener('click', toggle_reference_js_check_box, false);
  }
});




var loadTelefluContent = function (event) {
    event.preventDefault();
    var btn = $(this);
    var csrf = btn.attr("csrf");
    var project_id = btn.attr("project_id");
    $.ajax({
        url: btn.attr("href"),
        type: 'GET',
        data: {
            search_add_project_reference: $('#teleflu_search-input').val(),
            teleflu_reference: "1",
            project_id: project_id,
            csrfmiddlewaretoken: csrf,
        },
        success: function (data) {

          $('#teleflu_reference_table_div').html(data.my_content);
          telefluSelectedRefIds = [];

          if (data["references_count"] > 0){

          var elements = document.getElementsByName("teleflu_select_ref");
          for(var i = 0, n = elements.length; i < n; i++){
            elements[i].addEventListener("click", toggle_reference_js_check_box, false);
          }
          }
        }
    }
    )
  };
$('.load-teleflu-content').on('click', loadTelefluContent);
$('.teleflu_open').on('click', loadTelefluContent);


/// toggle checkbox
function toggle_reference_js_check_box(source) {
  var ref_id = $(source.target).attr('ref_id');
  if (source.target.checked) {
    if (telefluSelectedRefIds.indexOf(ref_id) === -1) {
      telefluSelectedRefIds.push(ref_id);
    }
  } else {
    telefluSelectedRefIds = telefluSelectedRefIds.filter(function(id) {
      return id !== ref_id;
    });
  }
};
